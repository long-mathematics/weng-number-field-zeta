# Independent mathematical audit of the all-large-rank counterexample

Internal AI review

5 December 2026

Scope: adversarial internal mathematical review of the defining Weyl
normalization, the all-rank composition formula, and the analytic proof
for every integer `n >= 256`. This is not an external referee report or
proof-assistant verification.

## Outcome

I found no mathematical gap in the reviewed proof. In particular, the
all-large-rank theorem does not rely on the preceding quadratic or
multiquadratic RH proof candidates, on a computed table of composition
masses, or on the separate rank-64 Arb certificate. Its remaining inputs
are the classical unconditional analytic properties of the completed
Riemann zeta function and the explicitly proved Weyl/composition identity.

## Checks actually performed

### 1. Identification with the stated Weng zeta function

I compared the defining Weyl period with the KKS zero-truncation definition
and checked the coordinate `x=s_KKS+n`. At the residue point the cross-root
arguments are `x-i-1` and `x-i`. The constant and variable normalizers are
`v_(n-2) Lambda(2)` and `Lambda(x-1)Lambda(x)` respectively. The longest
Weyl element requires these denominator factors, and every surviving
summand is cleared by them. The functional equation is `x -> n-x`.

I independently derived the cross-boundary rational denominators from
inverse permutation positions. This includes the descending adjacent
denominator `-2`, forcing `C_0=-1/2`. I also checked the internal inversion
product and run-boundary factors giving the composition weight `W`.
Separate exact Weyl enumeration for `n=4,...,8` confirms the formula with
formal independent completed-zeta constants, but is not used as a
substitute for its all-rank proof.

The resulting real zeros are zeros of the meromorphic zeta function
itself. No polynomial clearing factor is used. The specified completion
factor is strictly positive on the intervals used for the sign argument.

### 2. Real completed-factor comparison

I checked the centered Hadamard argument, including the absence of a
linear exponential factor, pairing with multiplicities, and convergence.
For a zero quartet the required difference is
`8uc(u^2+c^2+gamma^2-b^2)`, which is nonnegative because `c>=1/2` and
`|b|<1/2`. This proves the real shift comparison without assuming RH.

The product comparison applies it to the correctly sorted shifts. Aside
from `(0,1)`, these satisfy `1<=u<=n-2` and `u<=v<=n-1`. Comparing the
first factor with `X(x-1)` and the second with `X(x)` meets both shift
thresholds when `x>=n/2`, including the extreme shifts. The conversion
back to completed zeta functions introduces exactly four integer-distance
denominators, giving `n^4 epsilon^-4`. The proof uses this comparison only
on the real axis, where it has been established.

### 3. Initial constant and uniform mass induction

The parity minima of `Gamma_R(j)` occur at `j=7,8`; their elementary
lower bounds give `Lambda(j)>1/32`. Log-convexity and the displayed endpoint
bounds give `Lambda(s)<1` on `[2,15]`.

For a composition of `j<=31`, every part except a chosen largest part is
at most 15. This justifies the bound `|W(D)|/v_j<=32^(j-1)` and hence
`M_j<=64^(j-1)<=2^180<2^181`. This step does not assume that every
`v_j<=1` through 31.

I checked the split-ratio monotonicity, the endpoint comparison
`Lambda(16)>Lambda(2)`, the gamma-ratio inequality, the explicit doubling
of `Lambda(j)` for integer `j>=32`, and the resulting induction. They
yield exactly `M_j-1<=C(j-1)/Lambda(j)`, with `C=2^181`.

### 4. Global composition cuts and omitted seams

Concatenating positional block compositions is reversible once the cuts
are specified. Reversing the bottom composition does not create an extra
multiplicity. A global composition with `r` parts contributes at most
`(r+1)+binom(r+2,2)<=n^2` configurations across both sums combined.
Empty middle blocks are included.

At most two seam denominators disappear; each is at most `m=n-2`.
The product of block weights is therefore at most `m^2|W(D)|`. At most
four remaining rational denominators give `epsilon^-4`; the completed
product supplies `n^4 epsilon^-4`. The one-part global composition has
exactly the five terms listed in the paper. All other terms are counted
by `M_m-1`. Thus the stated bound
`C n^6 m^3 epsilon^-8/Lambda(m)` has no missing cut, seam, or factor of two.

### 5. Uniform sign argument

I checked the five one-run terms directly, including the sign and
normalization of the middle term. For `n=256`, the tail numerator is
below `2^277` and the denominator exceeds `2^382`. The tail bound decreases
for larger ranks because its numerator grows by less than two while the
denominator grows by more than two.

The remaining one-run terms have the stated bounds `2^-306` and
`2^-612`. The rational enclosure of pi gives the claimed endpoint margins
greater than `3*10^-6`. The full interval stays at distance at least `1/8`
from every integer pole. Holomorphy, positivity of the normalizer, and the
intermediate value theorem therefore give the real zeros in every rank
`n>=256`. The uniform-limit corollary follows from the same bounds and
the unique zero of the limiting function on the compact delta interval.

I read and reran the standard-library exact arithmetic certificate; all
48 checks passed. This verifies the finite constants, separately from the
analytic and combinatorial reasoning reviewed above.

## Editorial issue reported

At review time, the analytic section named
`all_large_ranks_certificate.py/json`, whereas the actual files were named
`self_contained_sign_certificate.py/json`. I reported this naming mismatch
to the analytic author for alignment. It is a reproducibility naming
issue, not a mathematical gap.
