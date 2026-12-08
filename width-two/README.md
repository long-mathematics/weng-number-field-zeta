# Counterexamples for the width-two Weng family

## Result

For the minimally completed **zero-truncation Weyl-period** zeta function
for `(SL_n, P_(n-2,2))/Q`, the all-rank Riemann hypothesis is false.

Use `x = s_KKS + n`, so the functional equation is `x <-> n-x` and the
critical line is `Re(x) = n/2`.

The manuscript proves two results:

1. **For every integer n >= 256**, there is a real zero in
   `(n-89/4, n-177/8)` and a reflected real zero in `(177/8, 89/4)`.
   This proof is elementary once the exact Weyl-residue formula is derived;
   it does not use numerical evaluations of zeta or any previous
   end-parabolic result.
2. **At n = 64**, full Arb evaluations certify a real zero in
   `(167/4, 335/8) = (41.75, 41.875)`, off the critical line `Re(x)=32`.

Both concern zeros of the actual meromorphic completed period. No
polynomial denominator clearing is used to create the zeros. The
normalizing factor divided out in the sign tests is strictly positive on
the relevant intervals.

We do not claim that 64 is the smallest rank with a counterexample, that
the displayed zeros are the only exceptional zeros, or that they are
simple. The proof also shows that zeros chosen from the large-rank
intervals satisfy `n - x_n -> pi/(pi-3)`.

## Contents

- `weng_width_two_counterexamples.pdf`: complete proof and verification details.
- `weng_width_two_counterexamples.tex`: standalone LaTeX source.
- `analytic/self_contained_sign_certificate.py`: exact-integer and rational
  checks of all finite constants in the proof for every n >= 256.
- `analytic/self_contained_sign_certificate.json`: its executed result.
- `diagnostics/real_sign_diagnostic.py`: full numerical composition evaluator.
- `diagnostics/certify_counterexample.py`: strict rank-64 sign certificate.
- `diagnostics/counterexample_certificate.json`: 384-bit certificate.
- `diagnostics/counterexample_certificate_768.json`: 768-bit rerun.
- `diagnostics/weyl_width_two.py`: independent exact Weyl enumeration and
  comparison with the composition formula in n = 4,...,8.
- `diagnostics/weyl_coefficients_n*.json`: the formal rational coefficient formulas.
- `diagnostics/verify_numeric_against_weyl.py`: ten independent evaluator checks.
- `diagnostics/verification_manifest.json`: numerical implementation metadata.
- `verify.py`: integrated reproduction driver.
- `AUDIT.md`: scope and results of the mathematical and implementation checks.
- `SHA256SUMS`: hashes of the distributed files.

The `diagnostics` directory also contains a detailed explanation of the
first/last-part matrix recurrence and the low-rank comparisons.

## Reproduction

The analytic proof can be read without running software. Its finite
arithmetic check needs only standard-library Python:

```bash
python analytic/self_contained_sign_certificate.py
```

The computational certificate was run with Python 3.12.16,
python-flint 0.9.0 (bundled FLINT 3.6.0), and SymPy 1.14.0. Install the
pinned dependencies in a suitable environment:

```bash
python -m pip install -r requirements.txt
python verify.py
```

The default driver checks the distributed hashes, reruns the exact
arithmetic certificate, and reruns the rank-64 certificate at 384 bits.
It writes the fresh results to `verification_replay/`.

To also rerun the 768-bit certificate, all five exact symbolic Weyl audits,
and the ten evaluator comparisons:

```bash
python verify.py --full
```

Keep Python assertions enabled; do not run these scripts with `python -O`.
To compile the standalone manuscript, use a working LaTeX installation or
`tectonic weng_width_two_counterexamples.tex`.

## Main arithmetic margins

For n >= 256, the normalized complete function differs from

`g(delta) = -pi/(6 delta) + 1/(2(delta-1))`

by less than `2^(-105) + 2^(-306) + 2^(-612)` throughout
`177/8 <= delta <= 89/4`, where `delta=n-x`.

The leading term is below `-3*10^(-6)` at `delta=89/4` and above
`+3*10^(-6)` at `delta=177/8`. The error is therefore far smaller than
the certified sign margins.

For n=64, set `F_n(x)=Z_n(x)/(v_(n-2) Lambda(x-1) Lambda(x))`. Both
precision runs certify exactly these simple rational bounds:

```text
-3118 < 10^9 F_64(167/4) < -3117
 3157 < 10^9 F_64(335/8) <  3158
```

Every possible pole of the composition expression is at an integer; each
sign interval lies strictly between consecutive integers. Continuity
therefore gives an actual real zero.

## Status

This is a research manuscript derived and checked in the present session.
It has an all-rank algebraic derivation, an independent elementary large-rank
proof, executed interval certificates, and independent low-rank symbolic
checks. It has not been externally refereed or formally verified in a proof
assistant. The existing weak RH theorem of Ki--Komori--Suzuki allows finitely
many exceptional zeros at a fixed rank and is compatible with this result.

The definitions are those of:

- Ki--Komori--Suzuki, *On the zeros of Weng zeta functions for Chevalley
  groups*, https://arxiv.org/abs/1011.4583, Definition 2.5.
- Komori, *Functional equations of Weng's zeta functions for (G,P)/Q*,
  https://arxiv.org/abs/1011.4582.
