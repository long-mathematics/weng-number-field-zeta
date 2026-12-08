#!/usr/bin/env python3
"""Independent exact audit of the quadratic covering set and squareclass spaces.

Uses only the standard library. Signed squareclasses are encoded as bit
vectors of prime valuations and a sign bit, independently of the source
enumerator's multiplication on squarefree signed radicands.
"""

from fractions import Fraction
import itertools
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent.parent


def factors(m):
    m = abs(m)
    result = []
    p = 2
    while p * p <= m:
        exponent = 0
        while m % p == 0:
            m //= p
            exponent += 1
        if exponent:
            result.append((p, exponent))
        p += 1
    if m > 1:
        result.append((m, 1))
    return result


def is_fundamental(D):
    if D in (0, 1):
        return False
    if D % 4 == 1:
        d = D
    elif D % 4 == 0 and (D // 4) % 4 in (2, 3):
        d = D // 4
    else:
        return False
    return all(e == 1 for p, e in factors(d))


def upper(text):
    # Parse decimal enclosures as exact rational numbers.
    if not text.startswith("["):
        return Fraction(text)
    pieces = text.strip("[]").split("+/-")
    assert len(pieces) == 2
    center, radius = (Fraction(s.strip()) for s in pieces)
    assert radius >= 0
    return center + radius


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled.")
    source = ROOT / "prior_proof/quadratic_weng_all_rank/verification/quadratic_comparisons_verified.jsonl"
    fields = [json.loads(line) for line in source.read_text().splitlines()]
    expected = {D for D in range(-2047, 4096) if is_fundamental(D)}
    assert len(fields) == len(expected) == 1873
    assert {f["discriminant"] for f in fields} == expected
    bad = set()
    good_bounds = 0
    for field in fields:
        rows = field["ranks"]
        assert [r["rank"] for r in rows] == list(range(3, 29))
        good = all(r["passed"] and r["method"] == (
            "rank_three_line_one" if r["rank"] == 3 else "positive") for r in rows)
        if not good:
            bad.add(field["discriminant"])
            continue
        for row in rows:
            n = row["rank"]
            assert len(row["bounds"]) == (1 if n % 2 else 2)
            assert all(upper(s) < 1 for s in row["bounds"])
            good_bounds += len(row["bounds"])
            if n > 3:
                lines = [Fraction(s) for s in row["lines"]]
                if n % 2:
                    assert lines == [Fraction(n, 2)]
                else:
                    delta = Fraction(n, 2) - lines[0]
                    assert 0 < delta < 1
                    assert lines == [Fraction(n, 2) - delta, Fraction(n, 2) + delta]
    summary = json.loads((ROOT / "multiquadratic_reduction/reduction_summary.json").read_text())
    assert sorted(bad) == summary["exceptional_quadratic_discriminants"]

    radicands = {D: D if D % 4 == 1 else D // 4 for D in bad}
    primes = sorted({p for d in radicands.values() for p, e in factors(d)})
    positions = {p: i + 1 for i, p in enumerate(primes)}
    def encode(d):
        bits = int(d < 0)
        for p, exponent in factors(d):
            assert exponent == 1
            bits ^= 1 << positions[p]
        return bits
    vectors = {encode(d): D for D, d in radicands.items()}
    assert len(vectors) == len(bad) == 138 and 0 not in vectors
    allowed = set(vectors)
    spaces = {1: {frozenset({0, a}) for a in allowed}}
    # Every two-dimensional plane consists of 0,a,b,a XOR b.
    spaces[2] = {frozenset({0, a, b, a ^ b})
                 for a, b in itertools.combinations(allowed, 2) if a ^ b in allowed}
    for dimension in (3, 4):
        extensions = set()
        for U in spaces[dimension - 1]:
            for a in allowed - U:
                coset = {a ^ u for u in U}
                if coset <= allowed:
                    V = frozenset(U | coset)
                    assert len(V) == 2 ** dimension
                    extensions.add(V)
        spaces[dimension] = extensions
    saved = json.loads((ROOT / "multiquadratic_reduction/candidate_spaces.json").read_text())
    for dimension, collection in spaces.items():
        actual = sorted(sorted(vectors[v] for v in U if v) for U in collection)
        assert actual == saved[str(dimension)]
    counts = {str(d): len(spaces[d]) for d in (1, 2, 3, 4)}
    assert counts == {"1": 138, "2": 266, "3": 40, "4": 0}
    result = {
        "field_records": len(fields), "transferable_quadratic_fields": len(fields) - len(bad),
        "transferable_bound_strings_checked_as_exact_rationals": good_bounds,
        "exceptional_quadratic_fields": len(bad),
        "maximum_exceptional_absolute_discriminant": max(abs(D) for D in bad),
        "independent_bit_vector_space_counts": counts,
        "all_candidate_spaces_match": True,
        "new_nonquadratic_fields": len(spaces[2]) + len(spaces[3]),
        "no_four_dimensional_exceptional_space": not spaces[4],
    }
    target = Path(__file__).with_name("independent_reduction_audit.json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
