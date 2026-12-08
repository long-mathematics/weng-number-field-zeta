"""Check exact comparison metadata, character identities and Taylor precision."""
from fractions import Fraction
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx, fmpz

ROOT = Path(__file__).resolve().parents[1] / "end-parabolic"
PRIOR = ROOT / "prior_proof/quadratic_weng_all_rank"
sys.path.insert(0, str(PRIOR))
sys.path.insert(0, str(ROOT / "multiquadratic_proof/comparisons"))
from quadratic_lfunction import QuadL, make_character
from audit_multiquadratic import check_lines, enclosure


def kronecker(D, a):
    """(D/a) for a > 0 via the 2-part and ordinary odd Jacobi symbol."""
    odd = a // (a & -a)
    if a != odd and D % 2 == 0:
        return 0
    two = -1 if (a // odd).bit_length() % 2 == 0 and D % 8 in (3, 5) else 1
    return two * int(fmpz(D).jacobi(odd))


def check_characters():
    count = bounds = 0
    fields = PRIOR / "verification/quadratic_comparisons_verified.jsonl"
    for line in fields.read_text().splitlines():
        field = json.loads(line)
        D = field["discriminant"]
        chi = make_character(D)
        assert field["conductor"] == abs(D) and field["conrey_label"] == chi.number()
        assert field["precision_bits"] == 256
        assert arb(field["L1"]) > 0 and arb(field["lambda2"]) > 0
        exponent = int(chi.group().exponent())
        q = abs(D)
        moment = 0
        logs = arb(0)
        for a in range(1, q + 1):
            e = chi.chi_exponent(a)
            expected = kronecker(D, a)
            if expected == 0:
                assert e is None
            else:
                assert 2 * int(e) == (0 if expected == 1 else exponent), (D, a)
            # At s = 1 use the finite Fourier formulas for the primitive
            # character. The quadratic Gauss sum is sqrt(D) with Im >= 0.
            if D < 0:
                moment += a * expected
            elif 2 * a < q and expected:
                logs += expected * (2 * (arb(a) / q).sin_pi()).log()
            count += 1
        # In the even case the two equal summands have been paired.
        value = (-arb.pi() * moment / q if D < 0 else -2 * logs) / arb(q).sqrt()
        assert value > 0 and value.overlaps(arb(field["L1"])), D
        for row in field["ranks"]:
            check_lines(row)
            if row["passed"]:
                for b in row["bounds"]:
                    assert enclosure(b)[1] < 1
                    bounds += 1
    ranks = json.loads((PRIOR / "verification/rational_comparisons.json").read_text())
    assert [row["rank"] for row in ranks] == list(range(29, 128))
    for row in ranks:
        check_lines(dict(row, method="positive"))
        assert all(enclosure(b)[1] < Fraction(403, 1000) for b in row["bounds"])
    print(f"Checked {count} character values, 1,873 L(1) values, {bounds} quadratic upper bounds and 99 rational ranks")


def check_taylor():
    # A small ambient cap must neither invalidate the remainder nor leak out.
    initial = ctx.cap
    try:
        ctx.cap = 10
        for D in (5, -3, -4, 8, -8, 313):
            f = QuadL(D)
            for s in (acb(17) / 16, acb(1, arb(1) / 16), acb(15, 1) / 16):
                val = f.L(s)
                direct = f.chi.l_function(s)
                assert val.is_finite() and direct.is_finite() and val.overlaps(direct), (D, s)
                assert ctx.cap == 10
            assert not f._coefficients()[63].contains(0)
    finally:
        ctx.cap = initial
    print("Checked 18 Taylor values against direct Dirichlet L evaluation and restored the series cap")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 256
    check_taylor()
    check_characters()
