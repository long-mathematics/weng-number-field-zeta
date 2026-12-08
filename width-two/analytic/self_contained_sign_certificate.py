"""Exact arithmetic checks for the all-n>=256 width-two counterexample.

Only Python's standard library is used. All proof inputs handled here are
integers or fractions: there are no floating-point, zeta, gamma, or Arb
evaluations. The analytic derivation and composition identity are in the
accompanying manuscript. This program checks their explicit constants.

Run:
    python self_contained_sign_certificate.py

The program writes self_contained_sign_certificate.json beside itself.
Assertions are not used, so running Python with -O cannot omit checks.
"""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json


CHECKS = []


def check(name, condition):
    if not condition:
        raise ArithmeticError("Certificate failed: " + name)
    CHECKS.append(name)


def atan_interval(q, terms=12):
    """Alternating-series enclosure of atan(1/q), as exact fractions."""
    check("arctangent input q=" + str(q), q > 1 and terms > 0)
    x = F(1, q)
    partial = sum(
        ((-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
         for k in range(terms)),
        F(0),
    )
    next_term = (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return min(partial, partial + next_term), max(partial, partial + next_term)


def main():
    # Machin's identity is verified by the exact tangent addition formula;
    # the proof in the manuscript establishes the required angle quadrant.
    t = F(1, 5)
    t2 = 2 * t / (1 - t * t)
    t4 = 2 * t2 / (1 - t2 * t2)
    check("tan(4 atan(1/5)) = 120/119", t4 == F(120, 119))
    check("Machin tangent difference is one",
          (t4 - F(1, 239)) / (1 + t4 * F(1, 239)) == 1)
    low5, high5 = atan_interval(5)
    low239, high239 = atan_interval(239)
    machin_low = 16 * low5 - 4 * high239
    machin_high = 16 * high5 - 4 * low239
    pi_low = F(314159, 100000)
    pi_high = F(3927, 1250)
    check("twelve-term Machin interval inside stated pi enclosure",
          pi_low < machin_low < machin_high < pi_high)
    check("3 < pi < 22/7 < 4",
          3 < pi_low < pi_high < F(22, 7) < 4)
    check("Lambda(2) < 1", pi_high / 6 < 1)

    # Positive mass bound: elementary initial range and induction constants.
    gamma7_lower = F(15, 8) * F(7, 22) ** 3
    gamma8_lower = 6 * F(7, 22) ** 4
    check("odd integer Gamma_R minimum exceeds 1/32",
          gamma7_lower > F(1, 32))
    check("even integer Gamma_R minimum exceeds 1/32",
          gamma8_lower > F(1, 32))
    lambda15_upper = F(2 * factorial(14), 4 ** 7 * factorial(7) * 3 ** 7)
    check("Lambda(15) upper bound equals 5005/5184",
          lambda15_upper == F(5005, 5184))
    check("Lambda(15) < 1", lambda15_upper < 1)
    C = 2 ** 181
    check("composition-mass initial bound through j=31",
          64 ** 30 == 2 ** 180 < C)
    lambda16_lower = factorial(7) * F(7, 22) ** 8
    check("Lambda(16) exceeds upper bound for Lambda(2)",
          lambda16_lower > F(11, 21) > pi_high / 6)
    growth_square_lower = F(31, 32) ** 2 * F(217, 44)
    check("Lambda(j+1)/Lambda(j) > 2 for j>=32: squared constant",
          growth_square_lower > 4)
    lambda32_lower = F(factorial(15), 4 ** 16)
    check("Lambda(32) > 64", lambda32_lower > 64)
    check("base j/Lambda(j) < 1/2", F(32) / lambda32_lower < F(1, 2))
    check("mass induction closes with 1+C/2 <= C",
          1 + F(C, 2) <= C)

    # Coefficients in ascending degree of the polynomial difference
    # 2(m+2)^2 - (m+1)(m+4) are all positive. This checks the identity
    # for every positive m, without sampling finitely many values of m.
    cut_difference = [
        a - b for a, b in zip((8, 8, 2), (4, 5, 1))
    ]
    check("generic positive cut-count polynomial",
          cut_difference == [4, 3, 1] and all(c > 0 for c in cut_difference))

    n = 256
    m = n - 2
    epsilon = F(1, 8)
    tail_numerator = C * n ** 6 * m ** 3 * epsilon ** (-8)
    check("tail numerator at n=256 is below 2^277",
          tail_numerator < 2 ** 277)
    sum126 = sum(j.bit_length() - 1 for j in range(1, 127))
    check("dyadic factorial exponent for 126!", sum126 == 636)
    check("126! > 2^636", factorial(126) > 2 ** 636)
    lambda254_lower = F(factorial(126), 4 ** 127)
    check("Lambda(254) > 2^382", lambda254_lower > 2 ** 382)
    actual_tail_bound = tail_numerator / lambda254_lower
    check("composition tail < 2^-105",
          actual_tail_bound < F(1, 2 ** 105))
    numerator_growth = F(257, 256) ** 6 * F(255, 254) ** 3
    check("tail numerator grows by a factor less than 2 for all n>=256",
          numerator_growth < 2)

    # Uniform elementary bounds for the two other one-run terms.
    check("Lambda(20) coarse upper bound < 2^32",
          2 * factorial(9) < 2 ** 32)
    check("Lambda(24) coarse upper bound < 2^32",
          2 * factorial(11) < 2 ** 32)
    sum115 = sum(j.bit_length() - 1 for j in range(1, 116))
    check("dyadic factorial exponent for 115!", sum115 == 570)
    check("115! > 2^570", factorial(115) > 2 ** 570)
    lambda232_lower = F(factorial(115), 4 ** 116)
    check("Lambda(232) > 2^338", lambda232_lower > 2 ** 338)
    check("middle one-run exponent", 338 - 32 == 306)
    check("reflected one-run exponent", 2 * 338 - 2 * 32 == 612)

    universal_error = F(1, 2 ** 105) + F(1, 2 ** 306) + F(1, 2 ** 612)
    check("universal normalized error < 10^-6",
          universal_error < F(1, 10 ** 6))
    endpoints = []
    for delta, wanted_sign in ((F(89, 4), -1), (F(177, 8), 1)):
        x = n - delta
        lower_integer = x.numerator // x.denominator
        pole_distance = min(x - lower_integer, lower_integer + 1 - x)
        check("endpoint right of critical line, delta=" + str(delta),
              F(n, 2) < x < n)
        check("endpoint in same pole-free interval, delta=" + str(delta),
              n - 23 < x < n - 22)
        check("distance from integer poles, delta=" + str(delta),
              pole_distance >= epsilon)
        check("x-1 exceeds 232, delta=" + str(delta), x - 1 > 232)
        check("delta and delta-1 in [20,24], delta=" + str(delta),
              20 <= delta - 1 <= delta <= 24)
        main_low = F(1, 2) / (delta - 1) - pi_high / (6 * delta)
        main_high = F(1, 2) / (delta - 1) - pi_low / (6 * delta)
        if wanted_sign < 0:
            check("exact negative main-term bound",
                  main_high == -F(703, 226950000))
            check("negative main-term margin > 3e-6",
                  main_high < -F(3, 10 ** 6))
            check("negative full normalized value < -2e-6",
                  main_high + universal_error < -F(2, 10 ** 6))
        else:
            check("exact positive main-term bound",
                  main_low == F(58, 18695625))
            check("positive main-term margin > 3e-6",
                  main_low > F(3, 10 ** 6))
            check("positive full normalized value > 2e-6",
                  main_low - universal_error > F(2, 10 ** 6))
        endpoints.append({
            "delta": str(delta),
            "x_at_rank_256": str(x),
            "main_term_strict_lower_bound": str(main_low),
            "main_term_strict_upper_bound": str(main_high),
            "certified_sign": wanted_sign,
            "full_normalized_absolute_margin_exceeds": "1/500000",
        })

    result = {
        "status": "passed",
        "theorem_scope": "Every integer n >= 256",
        "rank_base": n,
        "critical_line": "Re(x) = n/2",
        "right_real_root_interval": ["n - 89/4", "n - 177/8"],
        "left_real_root_interval": ["177/8", "89/4"],
        "normalization": "T_n(delta) = Z_n(n-delta)/(v_(n-2) Lambda(n-delta) Lambda(n-delta-1))",
        "positive_composition_mass_constant": str(C),
        "constant_power_of_two": 181,
        "pi_strict_enclosure": [str(pi_low), str(pi_high)],
        "arctangent_terms": 12,
        "composition_tail_strict_bound": "2^-105",
        "middle_one_run_strict_bound": "2^-306",
        "reflected_one_run_strict_bound": "2^-612",
        "total_error_strict_bound": "1/1000000",
        "minimum_distance_from_integer_poles": str(epsilon),
        "endpoints": endpoints,
        "check_count": len(CHECKS),
        "checks": CHECKS,
        "arithmetic": "Exact Python integers and fractions; no floating-point or special-function evaluations",
        "scope_note": (
            "This certificate checks the finite arithmetic in analytic_section.tex. "
            "The manuscript proves the analytic and combinatorial inequalities "
            "from the exact width-two composition identity and classical "
            "unconditional properties of the completed Riemann zeta function."
        ),
    }
    path = Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
