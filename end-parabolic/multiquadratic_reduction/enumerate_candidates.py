#!/usr/bin/env python3
"""Reproduce a finite multiquadratic reduction from the quadratic certificate archive.

This is an exact combinatorial audit of stored certificates, not a new proof or
an independent recomputation of the analytic interval enclosures.
Only Python's standard library is required.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from math import gcd, isqrt
from pathlib import Path
import re
import zipfile


ARCHIVE_SHA256 = "b8005b18319e36ec0f795a0cc0eaa17bfe2c9dfb7b6ba8c873c5820049517463"
RECORD_PATH = "quadratic_weng_all_rank/verification/quadratic_comparisons_verified.jsonl"
BALL = re.compile(r"^\[([^\[\]]+?)\s*\+/-\s*([^\[\]]+)\]$")


def squarefree(n):
    n = abs(n)
    return n > 0 and all(n % (p * p) for p in range(2, isqrt(n) + 1))


def fundamental(D):
    if D in (0, 1):
        return False
    if D % 4 == 1:
        return squarefree(D)
    return D % 4 == 0 and (D // 4) % 4 in (2, 3) and squarefree(D // 4)


def radicand(D):
    if not fundamental(D):
        raise ValueError(f"Not a quadratic fundamental discriminant: {D}")
    return D if D % 4 == 1 else D // 4


def discriminant(d):
    return d if d % 4 == 1 else 4 * d


def multiply(a, b):
    return a * b // gcd(abs(a), abs(b)) ** 2


def upper_endpoint(value):
    match = BALL.fullmatch(value.strip())
    if not match:
        return Fraction(value)
    center, radius = map(Fraction, match.groups())
    if radius < 0:
        raise ValueError("Negative ball radius")
    return center + radius


def extract_exceptional_discriminants(archive):
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest != ARCHIVE_SHA256:
        raise ValueError(f"Unexpected archive digest: {digest}")
    with zipfile.ZipFile(archive) as z:
        records = [json.loads(line) for line in z.read(RECORD_PATH).splitlines()]
    return audit_records(records, digest)


def audit_records(records, digest):
    actual = {record["discriminant"] for record in records}
    expected = {D for D in range(-2047, 4096) if fundamental(D)}
    if len(actual) != len(records) or actual != expected:
        raise ValueError("Discriminant records are duplicated or incomplete")

    exceptional = []
    good_fields = checked_bounds = 0
    for record in records:
        ranks = record["ranks"]
        if sorted(row["rank"] for row in ranks) != list(range(3, 29)):
            raise ValueError("Ranks 3 through 28 must each occur exactly once")
        good = all(
            row["passed"] and row["method"] == (
                "rank_three_line_one" if row["rank"] == 3 else "positive"
            )
            for row in ranks
        )
        if not good:
            exceptional.append(record["discriminant"])
            continue
        good_fields += 1
        for row in ranks:
            expected_length = 2 if row["rank"] % 2 == 0 else 1
            if len(row["bounds"]) != expected_length:
                raise ValueError("Unexpected number of comparison bounds")
            for value in row["bounds"]:
                if upper_endpoint(value) >= 1:
                    raise ValueError("A stored passing bound does not prove strict < 1")
                checked_bounds += 1

    return sorted(exceptional), {
        "archive_sha256": digest,
        "archive_record_path": RECORD_PATH,
        "quadratic_records": len(records),
        "transferable_fields_in_records": good_fields,
        "stored_bound_upper_endpoints_checked": checked_bounds,
    }


def enumerate_spaces(exceptional):
    """Enumerate every finite squareclass space with nonidentity part in B."""
    allowed = {radicand(D) for D in exceptional}
    spaces = {frozenset({1})}
    output = {}
    dimension = 0
    while spaces:
        dimension += 1
        extensions = set()
        for U in spaces:
            for a in allowed.difference(U):
                coset = {multiply(a, u) for u in U}
                if coset.issubset(allowed):
                    extensions.add(frozenset(U.union(coset)))
        output[str(dimension)] = sorted(
            sorted(discriminant(d) for d in U if d != 1)
            for U in extensions
        )
        spaces = extensions
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quadratic-archive", type=Path)
    parser.add_argument("--records", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.records:
        raw = args.records.read_bytes()
        exceptional, audit = audit_records([json.loads(s) for s in raw.splitlines()], hashlib.sha256(raw).hexdigest())
        audit["records_sha256"] = audit.pop("archive_sha256")
        del audit["archive_record_path"]
    elif args.quadratic_archive:
        exceptional, audit = extract_exceptional_discriminants(args.quadratic_archive)
    else:
        saved = json.loads(Path(__file__).with_name("reduction_summary.json").read_text())
        exceptional = saved["exceptional_quadratic_discriminants"]
        audit = {"input": "Saved discriminant list; archive endpoints not rechecked in this run."}

    spaces = enumerate_spaces(exceptional)
    counts = {dimension: len(entries) for dimension, entries in spaces.items()}
    expected_counts = {"1": 138, "2": 266, "3": 40, "4": 0}
    if counts != expected_counts:
        raise ValueError(f"Enumeration differs from recorded counts: {counts}")
    summary = {
        "status": "Enumeration only. See the separate extension certificates for the residual fields.",
        "family": "SL_n end parabolic over all multiquadratic number fields; zero-truncation Weyl-period normalization",
        "audit": audit,
        "exceptional_quadratic_discriminants": exceptional,
        "space_counts_by_dimension": counts,
        "new_candidate_fields": counts["2"] + counts["3"],
        "remaining_rank_range": [3, 28],
        "maximum_new_field_rank_pairs": 26 * (counts["2"] + counts["3"]),
    }
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        (args.output / "reduction_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        (args.output / "candidate_spaces.json").write_text(json.dumps(spaces, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "exceptional_quadratic_discriminants"}, indent=2))


if __name__ == "__main__":
    main()
