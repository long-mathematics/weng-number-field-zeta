# Width-two Weyl-period diagnostics: an off-critical real-zero certificate

The all-rank RH statement for the unmodified, minimally completed
zero-truncation family `(SL_n,P_(n-2,2))/Q` encounters a concrete obstruction.
The full composition expression at `n=64` has a real zero in

\[
\frac{167}{4}<x<\frac{335}{8},\qquad x=s_{\mathrm{KKS}}+64.
\]

The critical line is `Re(x)=32`. The interval lies wholly to its right.
Reflection gives another real zero in `(177/8,89/4)`.

The bridge from this certificate to the named Weng zeta function is the
all-rank Weyl/composition identity proved in the accompanying manuscript.
The diagnostics here independently verify that identity coefficient by
coefficient for ranks 4 through 8, and independently check its general
cross-boundary denominator calculation. No noninteger pole lies in the
displayed interval: all rational coefficient poles and all completed-zeta
poles in the formula occur at integers.

## Strict interval certificate

Write
\[
F_n(x)=\frac{Z_n(x)}{v_{n-2}\Lambda(x-1)\Lambda(x)}.
\]

The denominator is strictly positive on the displayed real interval.
The program `certify_counterexample.py` uses 384-bit Arb arithmetic and
includes every term of the full formula. It proves

\[
-3.118\cdot10^{-6}<F_{64}(167/4)<-3.117\cdot10^{-6},
\]
\[
3.157\cdot10^{-6}<F_{64}(335/8)<3.158\cdot10^{-6}.
\]

Continuity and the intermediate value theorem supply the real zero.
No conclusion about uniqueness is asserted by this certificate.

## Independent formula checks

`weyl_width_two.py` directly enumerates the surviving Weyl summands. Its
internal special values `L2,L3,...` are independent formal symbols. It
then compares the collected coefficients of each completed-factor product
with a separately implemented first/last-composition recurrence.

| n | Surviving Weyl summands | Completed-factor monomials | Formal identity and reflection |
|---:|---:|---:|---|
| 4 | 14 | 5 | Exact agreement |
| 5 | 37 | 8 | Exact agreement |
| 6 | 94 | 12 | Exact agreement |
| 7 | 232 | 17 | Exact agreement |
| 8 | 560 | 23 | Exact agreement |

`verify_numeric_against_weyl.py` evaluates these independently obtained
rational coefficient functions with Arb and compares them with the numeric
composition-matrix implementation at two real points for each rank. All ten
checks pass. The full formula also satisfies the same strict sign change
at `n=96,128`, at the points `x=n-89/4` and `x=n-177/8`; those additional
checks are diagnostics and are not needed for the rank-64 counterexample.

## General cross-boundary calculation

Let `m=n-2`. A surviving Weyl permutation is a concatenation of increasing
consecutive runs, descending between runs, on its first `m` positions.
The final two values either ascend consecutively or descend.

For a composition `C=(d_1,...,d_l)`, let
\[
W(C)=(-1)^{l-1}\frac{\prod_i v_{d_i}}{\prod_{i<l}(d_i+d_{i+1})}.
\]

In the descending case write the final values as `u=n-a` and `v=c+1`, with
`b=u-v-1` and `a+b+c=m`. The first block splits into the values above `u`,
between `v,u`, and below `v`.

- The high region's last run of length `d` gives denominator `a+1-x-d`.
- The low region's first run of length `e` gives `x-a-b-1-e`.
- The middle region's first and last runs give `x-a-2-d` and `a+b-x-e`.
- If `b=0`, the consecutive final values have inverse positions `(n,n-1)`;
  their rational denominator is `-2`. This gives the crucial `C_0=-1/2`.

The cross-root zeta quotients telescope to
`Lambda(x-a-1)Lambda(x-a-b)`. For the ascending consecutive case, the
boundary denominators are `a-x-d` and `x-a-2-e`, and the product is
`Lambda(x-a-1)Lambda(x-a)`.

Internal inversion products contribute the products of run masses;
internal run bridges contribute the factors `-(d_i+d_(i+1))`. This
explains the full composition formula and its constants, independently of
the finite symbolic checks.

## Published low-rank comparison

For `n=4`, the coefficient of `Lambda(x-1)Lambda(x)` is
\[
\frac{\Lambda(2)^2}{x-4}-\frac{\Lambda(2)}{x-3}
+\frac1{4(x-2)}.
\]
The square coefficient is `-1/[x(x-3)^2]`, the middle-product coefficient
is `1/[(x-3)(x-1)]-2Lambda(2)/[x(x-4)]`, and the other coefficients are
their reflections. These reproduce the standard width-two shape in KKS,
https://arxiv.org/pdf/1011.4583, p.4.

Weng's older `srh.pdf`, p.39, formula (4), uses `x=2s+1` and has these
coefficients except for an apparent missing square on the reflected
leading `Lambda(2)` factor. The printed version without that square breaks
its stated functional equation. The defining Weyl sum and the KKS minimal
normalizer, rather than that typographical error, determine the family.

## Reproduction

With python-flint and SymPy available:

```bash
python weyl_width_two.py --ranks 4 5 6 7 8
python verify_numeric_against_weyl.py
python certify_counterexample.py
python certify_counterexample.py --precision 768 --output counterexample_certificate_768.json
```

The strict certificate, including the source hashes, is recorded in
`counterexample_certificate.json`. The all-term diagnostic values for
64, 96, and 128 are in `real_sign_large_ranks.json`.
The higher-precision rerun is recorded separately in
`counterexample_certificate_768.json`; both runs assert the same strict
rational enclosures. Dependencies are Python 3.12.16, python-flint 0.9.0,
FLINT 3.6.0, and SymPy for the separate symbolic checks.
