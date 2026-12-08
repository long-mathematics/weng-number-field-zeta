# Weng zeta functions over number fields

Two maximal parabolics of $\mathrm{SL}_n$ give different answers to the zero-location question. Both papers use the Weyl period at truncation $T=0$ and a coordinate $x$ with reflection $x\mapsto n-x$. The critical line is $\Re x=n/2$.

| Family | Result in the manuscripts | Paper and source |
|---|---|---|
| End parabolic $P_{n-1,1}$ | All zeros lie on the line over every multiquadratic number field, including $\mathbb Q$, for every $n\ge2$. The argument also covers every number field at $n=2$ and every Galois number field at $n\ge29$. | [Full paper](end-parabolic/multiquadratic_weng_all_rank.pdf) · [TeX](end-parabolic/multiquadratic_weng_all_rank.tex) |
| Quadratic special case | The original proof treats all real and imaginary quadratic fields in every rank. The full paper incorporates it. | [Earlier paper](end-parabolic/prior_proof/quadratic_weng_all_rank/quadratic_weng_all_rank.pdf) · [TeX](end-parabolic/prior_proof/quadratic_weng_all_rank/quadratic_weng_all_rank.tex) |
| Width two $P_{n-2,2}$ over $\mathbb Q$ | The minimally completed period has off-line real zeros at $n=64$ and for every $n\ge256$. | [Counterexamples](width-two/weng_width_two_counterexamples.pdf) · [TeX](width-two/weng_width_two_counterexamples.tex) |

These are internally audited research manuscripts awaiting external review. They concern the indicated group periods. They make no claim about the classical Riemann hypothesis, other truncations or the identification of different lattice-integral conventions. The [finite-field project](https://github.com/long-mathematics/weng-higher-rank-zeta) is separate.

## Audit of 7 December 2026

**A correction was necessary.** The earlier contour code used a degree-64 remainder after computing only ten Taylor coefficients under the default series cap. The [proof review](audit/PROOF_REVIEW.md) gives a reproducible failure, the repair and the checks of the analytic arguments. Use the corrected verifier and records here for both end-parabolic papers. The original PDFs and LaTeX sources are preserved.

| Base fields in the finite calculation | Fields | Successful comparisons | Contours | Pairs |
|---|---:|---:|---:|---:|
| Quadratic | 1,873 | 48,458 | 240 | 48,698 |
| Degree 4 or 8 | 306 | 7,933 | 23 | 7,956 |
| Rational | 1 | 9 | 17 | 26 |
| **Total over ranks 3–28** | **2,180** | **56,400** | **280** | **56,680** |

The [combined coverage report](audit/combined_coverage.json) accounts for each required pair once. Positive bounds transfer through Galois extensions. Two exact enumerations give 138, 266, 40 and 0 exceptional squareclass spaces in dimensions 1 through 4. This excludes exceptions of higher dimension. The proofs handle the remaining rank and discriminant ranges analytically, using finite checks for the initial bounds.

For width two, each of the disjoint intervals

$$
(n-89/4,\ n-177/8)\quad\text{and}\quad(177/8,\ 89/4)
$$

contains a real zero for the ranks in the table. At rank 64 the first interval is $(41.75,41.875)$ and the line is at 32. A [separate 512-bit evaluator](audit/independent_width.py) checks the full expression and its reflection. The [endpoint enclosures](audit/width_evaluations.txt) also confirm the same sign change in the supplementary calculations at ranks 96 and 128. The large-rank argument uses explicit inequalities and an [exact arithmetic certificate](width-two/analytic/self_contained_sign_certificate.py). Neither result identifies the first exceptional rank.

## Reproduce

Use Python 3.13 with assertions enabled. The commands run from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The default command checks the distribution hashes, saved end-parabolic intervals and coverage, character values, finite formulas for $L(1,\chi)$, the Taylor regression, symbolic Weyl identities, both rank-64 precision runs and the independent 512-bit evaluation. It uses a temporary copy so the historical scripts can write their reports without changing this checkout.

For a complete arithmetic replay including adaptive contour subdivisions, run

```sh
python verify.py --full --workers 8
```

This also regenerates the rank and discriminant bounds, all three comparison branches, all 280 contours, the reduction from fresh quadratic records and the supplementary width-two diagnostics at 96 and 128. The contours dominate the runtime. Adjust the worker count for the available CPUs. For persistent outputs and details of the trusted arithmetic, see [verification notes](audit/REPRODUCTION.md).
