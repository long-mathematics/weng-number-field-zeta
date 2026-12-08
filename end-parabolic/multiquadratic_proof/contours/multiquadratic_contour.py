"""Rigorous right-half-plane zero counts for multiquadratic Weng halves.

The continuous image of every accepted boundary segment is enclosed by a
complex Arb rectangle excluding zero. Endpoint increments determine its
argument change because a convex rectangle avoiding zero has a continuous
argument of oscillation less than pi. No sampled-sign inference is used.

The zero-free exterior radius is the generic polynomial domination radius;
its validity uses the previously proved number-field shift comparison, not
a quadratic-specific gamma or discriminant estimate.
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from math import gcd, prod
from pathlib import Path
import argparse
import json
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "prior_proof" / "quadratic_weng_all_rank"))
sys.path.insert(0, str(ROOT / "multiquadratic_proof" / "comparisons"))

from flint import arb, acb, acb_series, ctx
from quadratic_lfunction import QuadL, is_fundamental_discriminant
from weng_certify import half_polys, big_radius


def validate_field(discriminants):
    """Exact closure and signature check for the complete quadratic subfields."""
    ds = tuple(sorted(map(int, discriminants)))
    if len(set(ds)) != len(ds) or not all(is_fundamental_discriminant(D) for D in ds):
        raise ValueError("Distinct fundamental discriminants required")
    degree = len(ds) + 1
    if degree < 1 or degree & (degree - 1):
        raise ValueError("Number of quadratic subfields must be 2^r-1")
    classes = {1} | {D if D % 4 == 1 else D // 4 for D in ds}
    if len(classes) != degree:
        raise ValueError("Repeated squareclass")
    for a in classes:
        for b in classes:
            if a * b // gcd(abs(a), abs(b)) ** 2 not in classes:
                raise ValueError("Quadratic subfields do not form a squareclass space")
    negative = sum(D < 0 for D in ds)
    if negative not in (0, degree // 2):
        raise ValueError("Inconsistent archimedean signature")
    r1, r2 = (degree, 0) if negative == 0 else (0, degree // 2)
    return ds, degree, r1, r2, prod(abs(D) for D in ds)


def zeta_one(s):
    """Enclose (s-1) zeta(s), including the removable value at one."""
    s = acb(s)
    if s.contains(1):
        return 1 + (s - 1) * acb_series([s], prec=1).zeta(deflate=True)[0]
    return (s - 1) * s.zeta()


class MultiQuadratic:
    def __init__(self, discriminants):
        self.discriminants, self.degree, self.r1, self.r2, self.abs_discriminant = validate_field(discriminants)
        self.factors = tuple(QuadL(D) for D in self.discriminants)
        self.base = arb(self.abs_discriminant).sqrt() / (
            arb.pi() ** (arb(self.degree) / 2) * arb(2) ** self.r2
        )
        assert self.base > 0

    def dirichlet_product(self, s):
        result = acb(1)
        for ql in self.factors:
            result *= ql.L(s)
        return result

    def shift_ratio(self, x, k, denominator=None):
        """X_K(x-k)/X_K(x), in the contour domain Re(x)>=n/2.

        Here X_K(s)=s(s-1) lambda_K(s). The conductor-discriminant
        formula gives |D_K|=prod_D |D|. Residue constants cancel.
        Gamma quotients are rising factorials, with Re(x-k)>0.
        """
        x, k = acb(x), int(k)
        if k == 0:
            return acb(1)
        s = x - k
        if denominator is None:
            denominator = zeta_one(x) * self.dirichlet_product(x)
        if self.r2:
            # Cancel the factor s/x against one Gamma(s)/Gamma(x).
            gamma_ratio = 1 / ((s + 1).rising(k) * s.rising(k) ** (self.r2 - 1))
        else:
            gamma_ratio = (s / x) / (s / 2).rising(arb(k) / 2) ** self.r1
        return (
            self.base ** (-k)
            * gamma_ratio
            * zeta_one(s)
            * self.dirichlet_product(s)
            / denominator
        )


def evaluate(n, polynomials, z, field):
    z = acb(z)
    x = z + arb(n) / 2
    denominator = zeta_one(x) * field.dirichlet_product(x)
    result = polynomials[0](z)
    for k in range(1, len(polynomials)):
        result += polynomials[k](z) * field.shift_ratio(x, k, denominator)
    return result


def certify(case):
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled")
    from multiquadratic_compare import build_multi
    # Imported legacy modules initialize ctx.prec; apply the requested
    # precision after those imports so it cannot be silently reset.
    ctx.prec = int(case.get("precision_bits", 256))

    n = int(case["rank"])
    if n < 3:
        raise ValueError("This verifier handles ranks at least three")
    field = MultiQuadratic(case["quadratic_discriminants"])
    lam, v, a, L = build_multi(field.discriminants, n - 1)
    polynomials = half_polys(n, a)
    radius = big_radius(polynomials)
    scale = polynomials[0][n - 2]
    assert scale > 0
    polynomials = [p * (1 / scale) for p in polynomials]
    point_cache = {}
    stats = {"boxes": 0, "accepted": 0, "max_depth": 0}

    def at(z):
        if z not in point_cache:
            point_cache[z] = evaluate(n, polynomials, acb(z.real, z.imag), field)
        return point_cache[z]

    def box(a, b):
        return acb(arb(a.real).union(arb(b.real)), arb(a.imag).union(arb(b.imag)))

    def edge(a, b, depth=0):
        stats["boxes"] += 1
        stats["max_depth"] = max(stats["max_depth"], depth)
        whole = evaluate(n, polynomials, box(a, b), field)
        if whole.is_finite() and not whole.contains(0):
            increment = (at(b) / at(a)).arg()
            if increment.is_finite() and abs(increment) < arb.pi() * arb(3) / 4:
                stats["accepted"] += 1
                return increment
        if depth >= 70:
            raise RuntimeError(("depth", field.discriminants, n, a, b, whole))
        c = (a + b) / 2
        if c == a or c == b:
            raise RuntimeError(("midpoint stagnation", field.discriminants, n, a, b))
        return edge(a, c, depth + 1) + edge(c, b, depth + 1)

    # Upper half of the CCW rectangle: R -> R+iR -> iR -> 0.
    # The lower half is the reversed conjugate and contributes equally.
    vertices = [complex(radius, 0), complex(radius, radius), complex(0, radius), complex(0, 0)]
    start = time.monotonic()
    total = sum((edge(a, b) for a, b in zip(vertices, vertices[1:])), arb(0)) / arb.pi()
    winding = total.unique_fmpz()
    assert winding is not None and int(winding) == (n - 1) // 2, (
        field.discriminants, n, total, stats
    )
    return {
        "field_id": case.get("field_id"),
        "quadratic_discriminants": list(field.discriminants),
        "degree": field.degree,
        "signature": [field.r1, field.r2],
        "absolute_discriminant": field.abs_discriminant,
        "rank": n,
        "radius": radius,
        "winding": int(winding),
        "winding_interval": total.str(100, more=True),
        "precision_bits": ctx.prec,
        "leading_coefficient": scale.str(100, more=True),
        "half_contour": True,
        **stats,
        "seconds": time.monotonic() - start,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--comparisons", type=Path)
    parser.add_argument("--discriminants", type=int, nargs="*")
    parser.add_argument("--rank", type=int)
    parser.add_argument("--output", type=Path, default=Path("multiquadratic_contours.jsonl"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.discriminants is not None:
        if args.rank is None:
            parser.error("--rank is required with --discriminants")
        cases = [{"quadratic_discriminants": args.discriminants, "rank": args.rank}]
    elif args.comparisons:
        cases = []
        for line in args.comparisons.read_text().splitlines():
            record = json.loads(line)
            for row in record["ranks"]:
                if not row["passed"]:
                    cases.append({"field_id": record["field_id"], "quadratic_discriminants": record["quadratic_discriminants"], "rank": row["rank"]})
    elif args.input:
        cases = json.loads(args.input.read_text())
    else:
        parser.error("Supply --input, --comparisons, or --discriminants with --rank")
    completed = set()
    if args.resume and args.output.exists():
        for line in args.output.read_text().splitlines():
            record = json.loads(line)
            completed.add((tuple(record["quadratic_discriminants"]), record["rank"]))
    cases = [case for case in cases if (tuple(sorted(case["quadratic_discriminants"])), case["rank"]) not in completed]
    print("Contours to verify:", len(cases), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("a" if args.resume else "w") as stream, ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(certify, case): case for case in cases}
        for i, future in enumerate(as_completed(futures), 1):
            result = future.result()
            stream.write(json.dumps(result) + "\n")
            stream.flush()
            print(i, len(cases), result["field_id"], result["rank"], result["winding"], result["accepted"], round(result["seconds"], 2), flush=True)


if __name__ == "__main__":
    main()
