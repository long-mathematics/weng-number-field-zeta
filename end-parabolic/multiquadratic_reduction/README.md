> **Historical reduction note, 5 December 2026.** The [complete manuscript](../multiquadratic_weng_all_rank.pdf) and [audit](../../audit/PROOF_REVIEW.md) supersede the status below. The current driver reads the expanded records using the new `--records` option.

# Next family: all multiquadratic fields, all ranks, end parabolic

Date: 5 December 2026.

## Recommendation and status

The next target is the zero-truncation Weyl-period family

\[
\widehat\zeta_K^{\mathrm{SL}_n/P_{n-1,1}},
\qquad n\ge2,\qquad
\operatorname{Gal}(K/\mathbb Q)\simeq(\mathbb Z/2\mathbb Z)^r,
\quad r\ge1.
\]

Use the affine normalization with functional equation under
\(s\mapsto1-s\). The desired conclusion is that every zero lies on
\(\Re s=1/2\).

This note gives a **finite reduction**, conditional on the preceding quadratic
proof candidate and its certificate framework. That preceding work has been
internally audited, but is not externally refereed or formally verified. This
note does not certify RH for the new fields listed here.

The existing positive comparison certificates reduce the new work to exactly
**266 fields of degree four and 40 fields of degree eight**. There are no
exceptional squareclass configurations of dimension four. Consequently every
multiquadratic field of degree at least 16 inherits the requisite positive
comparisons within that framework.

## Why positive certificates pass to extensions

For a number field \(K\), let

\[
\Lambda_K(s)=|D_K|^{s/2}\Gamma_{\mathbb R}(s)^{r_1}
\Gamma_{\mathbb C}(s)^{r_2}\zeta_K(s),\qquad
\rho_K=\operatorname*{Res}_{s=1}\Lambda_K(s),\qquad
\lambda_K(s)=\Lambda_K(s)/\rho_K.
\]

For a finite Galois extension \(K/F\), set
\(\Theta_{K/F}=\lambda_K/\lambda_F\). The Aramata–Brauer theorem gives
entireness of \(\zeta_K/\zeta_F\). The completed quotient is consequently
entire of order at most one, real, symmetric under \(s\mapsto1-s\), with
zeros in \(0<\Re s<1\), and has \(\Theta_{K/F}(1)=1\).

Its centered Hadamard product gives, on the real axis \(\sigma\ge1\),

\[
\frac{\Theta_{K/F}'(\sigma)}{\Theta_{K/F}(\sigma)}
=\sum_\rho\frac{\sigma-\Re\rho}{|\sigma-\rho|^2}\ge0.
\]

The real series is absolutely convergent. In particular,
\(\Theta_{K/F}(\sigma)\ge1\) and it is nondecreasing there. This argument
uses the classical zero strip, not RH for the quotient.

Define the coefficients used in the preceding proof by

\[
v_{K,j}=\prod_{h=2}^{j}\lambda_K(h),\qquad v_{K,1}=1,\qquad
r_K(i,j)=\frac{v_{K,i}v_{K,j}}{v_{K,i+j}}.
\]

Direct cancellation yields

\[
\frac{r_K(i,j)}{r_F(i,j)}
=\frac{\prod_{h=2}^{i}\Theta_{K/F}(h)}
       {\prod_{h=j+1}^{i+j}\Theta_{K/F}(h)}\le1.
\]

Pair the numerator factor at \(h\) with the denominator factor at
\(j+h\); the extra denominator factor at \(j+1\) is at least one.

The positive coefficient recurrence is

\[
L^K_{j,j}=1,\qquad
L^K_{j,d}=r_K(d,j-d)
\sum_{b=1}^{j-d}\frac{L^K_{j-d,b}}{d+b}\quad(d<j).
\]

Induction gives \(L^K_{j,d}\le L^F_{j,d}\). The positive Rouché error
is also increasing in these nonnegative inputs, so every strict positive
comparison over \(F\) transfers to \(K\), on the same comparison lines.
The rank-three auxiliary comparison transfers because
\(\lambda_K(2)\ge\lambda_F(2)\).

This does **not** assert that Weng RH generally ascends from a subfield.
Grouped signed-coefficient estimates and individual contour counts need not
transfer. The finite enumeration deliberately excludes fields that required
either of those methods in any low rank.

## Exact finite enumeration

The preceding archive contains all 1,873 quadratic fields in the bounded
discriminant ranges

\[
1<D<4096\quad\text{or}\quad-2048<D<0,
\]

with \(D\) fundamental. Its positive discriminant-tail bounds cover every
quadratic field outside these ranges. The stored low-rank interval is
\(3\le n\le28\). Rank two and ranks at least 29 are covered separately
in that proof candidate.

Of the 1,873 fields, 1,735 have an accepted transferable certificate in every
low rank. We checked the 67,665 displayed bound upper endpoints for those
fields as exact rational numbers, all strictly below one. This checks the
stored inequalities; it does not independently recompute their underlying
analytic interval enclosures.

Let \(B\) be the remaining set of 138 quadratic discriminants. Membership
means that at least one rank was not supplied with a passing transferable
method in the archive. It does not mean that the quadratic RH claim failed.
The largest absolute discriminant in \(B\) is 721.

A multiquadratic field corresponds to a finite squareclass subspace
\(V\subset\mathbb Q^\times/\mathbb Q^{\times2}\). Its quadratic subfields
are indexed by the nonidentity elements of \(V\). If any one of those
subfields is outside \(B\), its positive certificates transfer. A field
requiring fresh work must therefore have every nonidentity squareclass in
the finite set associated to \(B\).

The complete enumeration gives:

| Dimension of squareclass space | Field degree | Spaces with every nonidentity class in B |
|---:|---:|---:|
| 1 | 2 | 138 |
| 2 | 4 | 266 |
| 3 | 8 | 40 |
| 4 | 16 | 0 |

Every space of dimension greater than four contains a dimension-four
subspace. Thus the final zero count excludes exceptions in every higher
dimension as well; this is not an extrapolation from sampled fields.

The enumeration represents a fundamental discriminant by its signed
squarefree radicand, \(d=D\) if \(D\equiv1\pmod4\), and \(d=D/4\)
otherwise. Squareclass multiplication is

\[
a*b=ab/\gcd(|a|,|b|)^2.
\]

Starting from a subspace \(U\), every one-dimensional extension is
\(U\cup aU\), for some \(a\notin U\). We retain it exactly when all
members of \(aU\) belong to the allowed finite set, and deduplicate the
resulting sets. This construction enumerates all possible extensions.

The two nonquadratic degrees leave at most
\(306\cdot26=7,956\) new field/rank comparisons. This is a workload upper
bound, not a count of required contour certificates. Many pairs may pass
positive bounds immediately, and further inheritance can prune the list.

## Remaining proof work

For a multiquadratic field \(K\), write \(\mathcal D(K)\) for its
quadratic-subfield discriminants. Abelian zeta factorization and residue
normalization give

\[
\frac{\lambda_K(s)}{\Lambda_{\mathbb Q}(s)}
=\prod_{D\in\mathcal D(K)}
  \frac{\lambda_{\mathbb Q(\sqrt D)}(s)}{\Lambda_{\mathbb Q}(s)}.
\]

The residual degree-four fields use three quadratic factors and the
degree-eight fields use seven. Thus the existing quadratic Dirichlet
evaluation routines can be reused with certified products.

The next tasks are to assemble those factors, run the positive comparisons
in ranks 3 through 28, certify any residual zero counts, and audit the
combined analytic and finite-enumeration argument. No new multiquadratic
comparison or contour certificates have been run for this note.

## Later families

**All abelian fields, all ranks, the same end parabolic** are the larger
arithmetic successor. Nonreal Dirichlet characters should be paired with
their conjugates into entire real symmetric completed blocks. Uniform
conductor estimates and an effective finite character-group reduction would
then replace the particularly simple squareclass enumeration above.

**All cubic fields, all ranks** provide a separate extension to non-Galois
fields. Their zeta quotient by the Riemann zeta function is unconditionally
entire; the non-Galois case uses the standard two-dimensional representation
of the normal closure and Hecke theory. The remaining work includes rigorous
evaluation and complete bounded-discriminant enumeration beyond the current
quadratic-character machinery.

For a geometric extension, a conservative target is
\((\mathrm{SL}_N,P_{N-2,2})/\mathbb Q\), all \(N\ge4\). It retains type-A
Levi factors but introduces products of shifted completed zeta factors, so
the reduced half and its central zero-count argument require new proofs.
The symplectic isotropic-line family is also worth an early diagnostic;
it introduces a new root-system coefficient theory.

## Reproduction

Run with only the saved exceptional discriminants:

```bash
python enumerate_candidates.py
```

To reconstruct those discriminants and recheck the stored passing endpoints
from the preceding archive:

```bash
python enumerate_candidates.py \
  --quadratic-archive /path/to/quadratic_weng_all_rank_certificates.zip \
  --output /path/to/fresh-output
```

The expected archive SHA-256 is
`b8005b18319e36ec0f795a0cc0eaa17bfe2c9dfb7b6ba8c873c5820049517463`.
The script rejects a different archive and verifies completeness of the
fundamental-discriminant ranges. `candidate_spaces.json` identifies each
field by the complete list of its quadratic-subfield discriminants.
`reduction_summary.json` records counts, source identity, and the exceptional
discriminants. `audit.md` records an independent enumeration and check.

## Primary references

- Aramata–Brauer as stated for a normal extension over an arbitrary number
  field: Lemke Oliver, Thorner, and Zaman, *An approximate form of Artin's
  holomorphy conjecture and non-vanishing of Artin L-functions*, introduction,
  https://arxiv.org/pdf/2012.14422.
- Abelian field/character correspondence and Dedekind zeta factorization:
  Andrew V. Sutherland, MIT 18.785, Lecture 19 (2021), Theorem 19.15,
  https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec19.pdf.
- Cubic entireness: Shankar, Södergren, and Templier, *Central values of zeta
  functions of non-Galois cubic fields*, Proposition 3.1 (Hecke),
  https://link.springer.com/article/10.1007/s00222-025-01373-6.
- General Weng group/parabolic framework and fixed-rank weak RH:
  Ki, Komori, and Suzuki, *On the zeros of Weng zeta functions for Chevalley
  groups*, https://arxiv.org/pdf/1011.4583.
