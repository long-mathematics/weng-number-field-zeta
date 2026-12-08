"""Rigorous real comparisons for the 306 multiquadratic candidates.

The input lists all nontrivial quadratic-subfield discriminants of each
field. Exact squareclass closure verifies this association. For integers
j >= 2 the completed residue-one kernel is

    lambda_K(j) = Lambda_Q(j) * product_D C_D(j)/C_D(1),

where C_D is the completed primitive quadratic Dirichlet L-function.
All special-function values and arithmetic are FLINT/Arb balls. Every
acceptance tests a strict interval inequality. Both comparison and contour programs
use the same audited quadratic evaluator.

Run without Python -O: the assertions are part of the certificate.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "prior_proof/quadratic_weng_all_rank"
sys.path.insert(0, str(PRIOR))

from flint import acb, arb, ctx
from quadratic_lfunction import QuadL, is_fundamental_discriminant
from quadratic_certify import comparisons, integer_l_values, q_factors

ctx.prec = 256


def squareclass(D: int) -> int:
    assert is_fundamental_discriminant(D)
    return D if D % 4 == 1 else D // 4


def squareclass_product(a: int, b: int) -> int:
    return a * b // math.gcd(abs(a), abs(b)) ** 2


def fundamental_discriminant(d: int) -> int:
    return d if d % 4 == 1 else 4 * d


def field_metadata(discriminants, field_id=None):
    """Verify an exact character group and return its field invariants."""
    ds = tuple(sorted(map(int, discriminants)))
    assert len(ds) in (0, 3, 7)
    assert len(set(ds)) == len(ds)
    assert all(is_fundamental_discriminant(D) for D in ds)
    radicands = tuple(squareclass(D) for D in ds)
    group = set(radicands) | {1}
    degree = len(group)
    assert degree == len(ds) + 1 and degree in (1, 4, 8)
    assert all(squareclass_product(a, b) in group for a in group for b in group)
    assert all(squareclass_product(a, a) == 1 for a in group)
    assert {fundamental_discriminant(a) for a in group if a != 1} == set(ds)
    generated = {1}
    basis = []
    for a in sorted(group - {1}, key=lambda z: (abs(z), z)):
        if a not in generated:
            basis.append(a)
            generated |= {squareclass_product(a, b) for b in generated}
    assert generated == group and 2 ** len(basis) == degree
    odd = sum(D < 0 for D in ds)
    assert odd in (0, degree // 2)
    r1, r2 = degree - 2 * odd, odd
    return {
        "field_id": field_id,
        "degree": degree,
        "squareclass_dimension": len(basis),
        "squareclass_basis": basis,
        "quadratic_discriminants": list(ds),
        "absolute_discriminant": math.prod(abs(D) for D in ds),
        "signature": [r1, r2],
    }


def enumerate_fields(candidate_file):
    source = json.loads(Path(candidate_file).read_text())
    fields = []
    for dimension, expected in ((2, 266), (3, 40)):
        rows = sorted(tuple(sorted(map(int, row))) for row in source[str(dimension)])
        assert len(rows) == expected and len(set(rows)) == expected
        for index, ds in enumerate(rows, 1):
            field = field_metadata(ds, f"mq{2**dimension}_{index:03d}")
            assert field["squareclass_dimension"] == dimension
            fields.append(field)
    assert len(fields) == 306
    return fields


@lru_cache(None)
def quadratic_integer_data(D: int, maxj=27, precision_bits=256):
    """Native point L-values and normalized completed quadratic blocks."""
    assert ctx.prec == precision_bits
    ql = QuadL(D)
    values = integer_l_values(ql, maxj, fast=False)
    base_gamma = (arb(1 + ql.a) / 2).gamma()
    logqpi = (arb(ql.q) / arb.pi()).log()
    factors = [None, arb(1)]
    for j in range(2, maxj + 1):
        gamma = (arb(j + ql.a) / 2).gamma() / base_gamma
        factor = (logqpi * arb(j - 1) / 2).exp() * gamma * values[j] / ql.L1
        assert factor.is_finite() and factor > 0
        factors.append(factor)
    return ql, values, factors


def kernel_values(discriminants, maxj=27, verify_direct=True):
    """Build lambda_K(j), with an independent signature-formula check."""
    meta = field_metadata(discriminants)
    qq = q_factors(maxj)
    ds = meta["quadratic_discriminants"]
    data = [quadratic_integer_data(D, maxj, ctx.prec) for D in ds]
    lam = [None, None]
    for j in range(2, maxj + 1):
        value = qq[j]
        for _, _, factors in data:
            value *= factors[j]
        assert value.is_finite() and value > 0
        lam.append(value)

    if verify_direct:
        # kappa_K=Res zeta_K=product_D L(1,chi_D). The absolute
        # discriminant is product_D |D| by conductor-discriminant.
        kappa = math.prod((ql.L1 for ql, _, _ in data), start=arb(1))
        assert kappa > 0
        r1, r2 = meta["signature"]
        logdisc = arb(meta["absolute_discriminant"]).log()
        pi = arb.pi()
        for j in range(2, maxj + 1):
            zeta_k = arb(j).zeta()
            for _, values, _ in data:
                zeta_k *= values[j]
            gamma_r = (-arb(j) * pi.log() / 2).exp() * (arb(j) / 2).gamma()
            # Gamma_C(j)/Gamma_C(1) = pi * 2*(2*pi)^(-j)*Gamma(j).
            gamma_c_normalized = 2 * pi * (-arb(j) * (2 * pi).log()).exp() * arb(j).gamma()
            direct = (logdisc * arb(j - 1) / 2).exp()
            direct *= gamma_r**r1 * gamma_c_normalized**r2 * zeta_k / kappa
            assert direct.is_finite() and direct > 0
            assert lam[j].overlaps(direct), (ds, j, lam[j], direct)
            # Both formulas are proven identities; overlap additionally
            # checks implementation consistency without replacing the
            # certified product enclosure used below.
    return lam


def build_multi(discriminants, maxj=27, verify_direct=True):
    """Return (lambda, v, signed coefficients, positive majorants)."""
    lam = kernel_values(discriminants, maxj, verify_direct)
    v = [arb(1) for _ in range(maxj + 1)]
    signed = [None for _ in range(maxj + 1)]
    positive = [None for _ in range(maxj + 1)]
    for j in range(1, maxj + 1):
        if j > 1:
            v[j] = v[j - 1] * lam[j]
        signed[j] = [arb(0) for _ in range(j + 1)]
        positive[j] = [arb(0) for _ in range(j + 1)]
        signed[j][j] = v[j]
        positive[j][j] = arb(1)
        for d in range(1, j):
            signed[j][d] = -v[d] * sum(
                (signed[j-d][b] / (d+b) for b in range(1, j-d+1)), arb(0))
            ratio = v[d] * v[j-d] / v[j]
            positive[j][d] = ratio * sum(
                (positive[j-d][b] / (d+b) for b in range(1, j-d+1)), arb(0))
        assert v[j] > 0
    return lam, v, signed, positive


def exact_upper(text):
    """Parse either a stored ball or a stored rigorous upper endpoint."""
    import re
    match = re.fullmatch(r"\[(.*) \+/- (.*)\]", text)
    if match:
        return Fraction(match[1]) + Fraction(match[2])
    return Fraction(text)


def certify_field(field):
    started = time.monotonic()
    ds = field["quadratic_discriminants"]
    lam, v, signed, positive = build_multi(ds, 27)
    rows = comparisons(lam, v, signed, positive)
    assert [r["rank"] for r in rows] == list(range(3, 29))
    for row in rows:
        if row["passed"]:
            assert all(exact_upper(b) < 1 for b in row["bounds"])
            n = row["rank"]
            leading = sum(signed[n-1][1:], arb(0))
            assert leading > 0, (field["field_id"], n, leading)
            row["positive_leading_coefficient"] = leading.str(80, more=True)
    return {
        **field,
        "precision_bits": ctx.prec,
        "l_value_method": "native_arb",
        "normalization_check": "quadratic_blocks_and_direct_signature_formulas_overlap",
        "character_conrey_labels": [
            int(quadratic_integer_data(D, 27, ctx.prec)[0].chi.number()) for D in ds
        ],
        "lambda_integer_values": {str(j): lam[j].str(80, more=True) for j in range(2, 28)},
        "ranks": rows,
        "unresolved_ranks": [r["rank"] for r in rows if not r["passed"]],
        "seconds": time.monotonic() - started,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O; assertions are required.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path,
                        default=HERE.parents[1] / "multiquadratic_reduction/candidate_spaces.json")
    parser.add_argument("--output-dir", type=Path, default=HERE)
    parser.add_argument("--field-id", action="append", default=[])
    parser.add_argument("--q-only", action="store_true",
                        help="Verify the rational base field, with an empty character list.")
    parser.add_argument("--precision", type=int, default=256)
    args = parser.parse_args()
    ctx.prec = args.precision
    assert ctx.prec >= 256
    fields = ([field_metadata([], "mq1_Q")] if args.q_only
              else enumerate_fields(args.candidates))
    if args.field_id:
        requested = set(args.field_id)
        fields = [f for f in fields if f["field_id"] in requested]
        assert {f["field_id"] for f in fields} == requested
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = {
        "candidate_file_sha256": hashlib.sha256(args.candidates.read_bytes()).hexdigest(),
        "precision_bits": ctx.prec,
        "fields": fields,
        "source_hashes": {name: hashlib.sha256((PRIOR / name).read_bytes()).hexdigest()
                          for name in ("weng_certify.py", "quadratic_lfunction.py", "quadratic_certify.py")},
    }
    (args.output_dir / "field_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    unresolved = []
    method_counts = {}
    started = time.monotonic()
    with (args.output_dir / "comparisons.jsonl").open("w") as stream:
        for index, field in enumerate(fields, 1):
            record = certify_field(field)
            stream.write(json.dumps(record) + "\n")
            stream.flush()
            for row in record["ranks"]:
                key = row["method"] if row["passed"] else "unresolved"
                method_counts[key] = method_counts.get(key, 0) + 1
            if record["unresolved_ranks"]:
                task = {key: record[key] for key in
                        ("field_id", "degree", "quadratic_discriminants", "signature", "absolute_discriminant")}
                task["ranks"] = record["unresolved_ranks"]
                unresolved.append(task)
                (args.output_dir / "unresolved.json").write_text(json.dumps(unresolved, indent=2) + "\n")
                print("UNRESOLVED", json.dumps(task), flush=True)
            if index % 25 == 0 or index == len(fields):
                print("Completed", index, "of", len(fields), "fields; methods", method_counts, flush=True)
    (args.output_dir / "unresolved.json").write_text(json.dumps(unresolved, indent=2) + "\n")
    summary = {
        "fields": len(fields),
        "field_rank_pairs": 26 * len(fields),
        "method_counts": method_counts,
        "unresolved_fields": len(unresolved),
        "unresolved_pairs": sum(len(t["ranks"]) for t in unresolved),
        "seconds": time.monotonic() - started,
        "quadratic_characters_evaluated": quadratic_integer_data.cache_info().currsize,
    }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
