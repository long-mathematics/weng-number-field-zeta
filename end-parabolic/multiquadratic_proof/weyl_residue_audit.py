#!/usr/bin/env python3
"""Independent exact low-rank checks of the generic Weyl-residue algebra.

Requires SymPy. The lambda(2), ..., lambda(n-1) values are independent
formal symbols. This is an implementation audit, not the all-rank proof.
The Weyl calculation does not import the coefficient/certificate modules.
"""

import itertools
import json
from functools import lru_cache
from pathlib import Path

import sympy as S


def audit_rank(n):
    x = S.Symbol("x")
    m = n - 1
    lam = {1: S.Integer(1), **{j: S.Symbol(f"L{j}") for j in range(2, n)}}
    v = {0: S.Integer(1), 1: S.Integer(1)}
    for j in range(2, n):
        v[j] = v[j - 1] * lam[j]

    @lru_cache(None)
    def B(j, u):
        if not j:
            return S.Integer(1)
        return sum(v[d] * B(j - d, -d) / (u - d) for d in range(1, j + 1))

    # Direct evaluation of every surviving Weyl summand at the residue point.
    # lam[1]=1 represents the residue of lambda(1+z), not its undefined value.
    coefficients = [S.Integer(0) for _ in range(n)]
    surviving = 0
    for permutation in itertools.permutations(range(1, n + 1)):
        w = (None,) + permutation
        if any(not (w[i] > w[i + 1] or w[i + 1] == w[i] + 1)
               for i in range(1, n - 1)):
            continue
        surviving += 1
        inverse = {w[i]: i for i in range(1, n + 1)}
        coefficient = v[m]
        for i in range(1, n):
            for j in range(i + 1, n):
                if w[i] > w[j]:
                    coefficient *= lam[j - i] / lam[j - i + 1]
        for r in range(1, n):
            u, z = inverse[r], inverse[r + 1]
            if u < n and z < n:
                if z == u + 1:
                    continue  # Residue of the coordinate rational pole.
                denominator = S.Integer(z - u - 1)
            elif z == n:
                denominator = x - u - 1
            else:
                denominator = -x + z - 1
            coefficient /= denominator
        k = n - w[n]
        assert all((w[i] > w[n]) == (i <= k) for i in range(1, n))
        coefficients[k] += S.cancel(coefficient)

    coefficients = [S.cancel(c) for c in coefficients]
    for k in range(n):
        predicted = B(k, k - x) * B(m - k, x - k - 1)
        assert S.cancel(coefficients[k] - predicted) == 0, (n, k)
        reflected = coefficients[m - k].subs(x, n - x)
        assert S.cancel(coefficients[k] - reflected) == 0, (n, k, "reflection")

    def a(j, d):
        return v[d] * B(j - d, -d)

    # Compute all left residue sums directly from the Weyl coefficients.
    # At x=j, k=j-1 contributes the lambda pole of residue +1; smaller
    # k contributes the rational pole times the regular lambda(j-k).
    for j in range(1, n):
        residue = coefficients[j - 1].subs(x, j)
        for k in range(j - 1):
            residue += S.residue(coefficients[k], x, j) * lam[j - k]
        square_kernel = -sum(
            a(j, d) * a(n - j, e) / (d + e - 1)
            for d in range(1, j + 1) for e in range(1, n - j + 1)
        )
        assert S.cancel(residue - square_kernel) == 0, (n, j, "residue")
        if n % 2 == 0 and j == n // 2:
            r = j
            derivative = (-1) ** r * S.factorial(r) ** 2
            asserted = (-1) ** (r + 1) * S.factorial(r) ** 2 * sum(
                a(r, d) * a(r, e) / (d + e - 1)
                for d in range(1, r + 1) for e in range(1, r + 1)
            )
            assert S.cancel(derivative * residue - asserted) == 0

    return {
        "rank": n,
        "surviving_permutations": surviving,
        "formal_composition_coefficients_match": True,
        "reflection_coefficients_match": True,
        "all_internal_residue_identities_match": True,
        "central_square_checked": n % 2 == 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Assertions must remain enabled.")
    result = {"method": "Exact symbolic enumeration of Weyl summands",
              "sympy_version": S.__version__,
              "ranks": [audit_rank(n) for n in range(2, 7)]}
    target = Path(__file__).with_name("weyl_residue_audit.json")
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
