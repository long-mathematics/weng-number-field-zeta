"""Second width-two evaluator using unscaled last-part recursion throughout."""
import argparse
from fractions import Fraction
from functools import cache
import json
from pathlib import Path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[1]
DIAG = ROOT / "width-two/diagnostics"


def evaluate(n, point):
    """Return Z(x) and the positive scale at a nonintegral rational x > 2."""
    def real(t):
        return arb(t.numerator) / t.denominator

    @cache
    def completed(t):
        # Evaluate even negative nonintegral arguments directly.
        s = real(t)
        return s.zeta() * (s / 2).gamma() / arb.pi() ** (s / 2)

    m = n - 2
    v = [arb(1), arb(1)]
    for h in range(2, m + 1):
        v.append(v[-1] * completed(h))

    @cache
    def B(j, u):
        if j == 0:
            return arb(1)
        return sum(v[d] * B(j - d, -d) / real(u - d) for d in range(1, j + 1))

    @cache
    def C(j, u, t):
        if j == 0:
            return -arb(1) / 2
        # A single run has both end denominators. For every longer
        # composition, deleting d turns its last seam into 1/(-d-e).
        total = v[j] / (real(u - j) * real(t - j))
        for d in range(1, j):
            total += v[d] * C(j - d, u, -d) / real(t - d)
        return total

    x = point
    total = arb(0)
    for a in range(m + 1):
        y = x - a
        total += completed(2) * B(a, -y) * B(m - a, y - 2) * completed(y - 1) * completed(y)
        for b in range(m - a + 1):
            total += (B(a, 1 - y) * C(b, y - 2, b - y) * B(m - a - b, y - b - 1)
                      * completed(y - 1) * completed(y - b))
    scale = v[m] * completed(x) * completed(x - 1)
    assert scale > 0 and total.is_finite()
    C.cache_clear()
    B.cache_clear()
    return total, scale


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--additional", action="store_true", help="Include ranks 96 and 128")
    args = parser.parse_args()
    ctx.prec = 512
    archived = [json.loads((DIAG / f"counterexample_certificate{suffix}.json").read_text())
                for suffix in ("", "_768")]
    for i, (x, lower) in enumerate([(Fraction(167, 4), -3118), (Fraction(335, 8), 3157)]):
        z, scale = evaluate(64, x)
        reflected, _ = evaluate(64, 64 - x)
        assert z.overlaps(reflected)
        normalized = z / scale
        assert lower < 10**9 * normalized < lower + 1
        for run in archived:
            record = run["records"][i]
            assert Fraction(record["x"]) == x and normalized.overlaps(arb(record["normalized_zeta"]))
        print(f"x = {x}, F_64 = {normalized.str(32)}, reflection and both precision records agree")

    if args.additional:
        data = json.loads((DIAG / "real_sign_large_ranks.json").read_text())
        assert len(data) == 6
        for i, row in enumerate(data[2:]):
            n = (96, 128)[i // 2]
            x = n - (Fraction(89, 4), Fraction(177, 8))[i % 2]
            assert row["n"] == n and Fraction(row["x"]) == x
            z, scale = evaluate(n, x)
            reflected, _ = evaluate(n, n - x)
            value = z / scale
            assert z.overlaps(reflected) and value.overlaps(arb(row["normalized_full_value"]))
            assert value * (-1, 1)[i % 2] > 0
            print(f"x = {x}, F_{n} = {value.str(32)}, reflection and diagnostic agree")


if __name__ == "__main__":
    main()
