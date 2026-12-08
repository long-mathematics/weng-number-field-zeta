# Mathematical and implementation audit

## Scope

The object is the minimally completed, zero-truncation (`T=0`) Weyl-period
zeta function for `(SL_n,P_(n-2,2))/Q`. The coordinate is
`x=s_KKS+n`; the functional equation is `x <-> n-x`.

The exact normalizer is

`v_(n-2) Lambda(2) Lambda(x-1) Lambda(x)`.

The result for every `n>=256` has an analytic proof independent of the
previous end-parabolic work and independent of numerical special-function
evaluation. The smaller counterexample at `n=64` uses certified Arb
sign evaluations of the complete finite formula.

## Algebra checked

- The defining Weyl expression and its normalization were compared with
  Ki--Komori--Suzuki, Definition 2.5, and Komori's residue formula.
- At a generic residue point the only local singular hyperplanes are the
  retained coordinate hyperplanes. The surviving-permutation condition
  follows from the disjoint rational-pole and simple-root zeta-pole cases.
- The run weights, both telescoping cross-root products, and every boundary
  denominator were derived directly from inverse positions of adjacent
  values.
- For descending adjacent final values, the inverse positions are `(n,n-1)`.
  Their denominator is exactly `-2`. This confirms the essential `C_0=-1/2`.
- The completion contains exactly the two variable factors `Lambda(x-1)`
  and `Lambda(x)`. A positive scalar normalization cannot change the relative
  signs of the two endpoint terms.
- Reflection is obtained directly by exchanging the outer block sizes.
- Every possible pole of each summand is an integer. No unproved claim
  that all internal integer poles cancel is used.

The independent formal Weyl enumeration reproduced every coefficient and
the functional equation for n=4,5,6,7,8, with 14,37,94,232,560 surviving
terms respectively. The full formula is proved for arbitrary n in the
manuscript; the finite enumeration checks its implementation.

## Analytic proof checked

- The real shifted-X comparison follows from the centered Hadamard product
  and the unconditional zero strip. No classical Riemann hypothesis is used.
- The initial positive mass bound through j=31 uses only
  `Lambda(j)>1/32`, `Lambda(s)<1` for `2<=s<=15`, and the number of ordered
  compositions. The constant `C=2^181` is derived explicitly.
- Log-convexity gives the split-ratio bound and growth by a factor greater
  than two from j=32 onward, completing the mass induction.
- A fixed global composition with r parts has r+1 ascending placements
  and `(r+1)(r+2)/2` descending placements. Concatenation removes at most
  two seam denominators, each bounded by m=n-2.
- The four remaining rational denominators and four completed-factor
  denominators are uniformly bounded using the distance to the integers.
  This yields the stated tail `C*n^6*(n-2)^3*epsilon^(-8)/Lambda(n-2)`.
- The five contributions of the one-part composition were all retained.
  The dominant term is `g(delta)=-pi/(6delta)+1/(2(delta-1))`.
- The dyadic factorial bounds give tail `<2^-105`, middle term `<2^-306`,
  and reflected term `<2^-612`, for every n>=256 on the entire stated
  delta interval.
- Exact endpoint signs and absence of poles imply actual real zeros by
  the intermediate value theorem. No polynomial clearing factor is used.
- Uniform convergence to g on the fixed interval proves the stated
  asymptotic location without assuming uniqueness or simplicity.

## Executed verification

The integrated reproduction driver was executed with `--full` and all
five stages passed:

| Stage | Executed result |
|---|---|
| Elementary large-rank certificate | 48 exact integer/Fraction checks passed |
| Complete rank-64 expression, 384 bits | Both strict rational sign bounds passed |
| Complete rank-64 expression, 768 bits | The same strict sign bounds passed |
| Exact Weyl enumeration | All coefficients and reflections matched for n=4,...,8 |
| Numeric evaluator against direct Weyl coefficients | All ten comparisons passed |

The run records are included under `verification_executed/`. The reported
zero initial hash count refers to this pre-packaging execution; the final
distributed files and the archive contents were subsequently checked
against `SHA256SUMS` during packaging. The reproduction driver checks that
manifest before replay when run from the distributed package.

The 14-page PDF compiled without overfull boxes or unresolved references.
All 14 rendered pages were visually inspected. The downloadable standalone
LaTeX source contains the complete manuscript, including all proof sections.

## Limits of the result

The work establishes a counterexample family, not a classification of
exceptional zeros. It does not determine the smallest failing rank or the
uniqueness or simplicity of the displayed zeros. It concerns the exact
zero-truncation group-period convention stated above. The manuscript has
not been externally refereed or formally checked in a proof assistant.


An additional independent adversarial review is included in `diagnostics/audit.md`. It found no mathematical gap. The filename mismatch noted there was corrected before final compilation and packaging.
