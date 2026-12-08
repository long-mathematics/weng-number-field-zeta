# Proof review and correction

Reviewed on 7 December 2026. The three papers retain their original text. This note supersedes the earlier execution statements for the end-parabolic contour calculations. All claims here concern the explicitly defined Weyl periods at truncation parameter $T=0$. The review is internal. The analytic arguments have not been formalized or externally refereed.

## Correction to both end-parabolic computations

The original quadratic evaluator used a Cauchy remainder starting at degree 64. Under python-flint 0.9.0 the ambient series cap defaults to 10. With this cap, taking the Dirichlet series of an input constructed with `prec=64` returned a series of precision 10. Reading the missing coefficients yielded zeros. The resulting enclosure can fail even at a single point.

For the primitive character of discriminant 5 and $s=17/16$, at 256 bits the original Taylor value minus a direct Dirichlet evaluation had real part about $6.07361\cdot10^{-19}$ with radius below $8\cdot10^{-57}$. The two enclosures were disjoint. This invalidates the general enclosure justification of the earlier code. Repeating its winding counts alone would leave that gap open.

The [corrected evaluator](../end-parabolic/prior_proof/quadratic_weng_all_rank/quadratic_lfunction.py) raises the cap when constructing the input and evaluating the series, checks the returned precision, then restores the previous cap in a finally block. Both contour programs use this source. The computation uses separate worker processes. For $|s-1|\le r<1/8$, partial summation and $|\sum_{m\le t}\chi(m)|\le q$ bound the function by $3q$ on the circle of radius $1/2$. The sum of omitted terms is bounded by

$$
3q\frac{(2r)^{64}}{1-2r}.
$$

The verifier adds this bound to both coordinate radii. Near one the Riemann factor uses deflated zeta. Indeterminate boxes must be subdivided. The [regression checks](check_inputs.py) force a cap of ten, compare 18 off-center evaluations against direct FLINT values, verify a nonzero degree-63 coefficient for each of six test characters and check cap restoration. The correction affects neither integer comparisons nor the width-two proof.

## End parabolic

Section numbers refer to the [multiquadratic paper](../end-parabolic/multiquadratic_weng_all_rank.pdf). It includes the analytic core of the [quadratic paper](../end-parabolic/prior_proof/quadratic_weng_all_rank/quadratic_weng_all_rank.pdf).

1. **Residues and normalization, §§2–3.** Dividing the completed Dedekind function by its residue gives simple-root residue one and preserves every Weyl ratio. Start with the free coordinate far to the right. At a Levi simple root the only pole comes from an inversion or an adjacent ascent. Longer positive roots have height at least two. No mixed polar hyperplane passes through this residue point. The surviving ascending intervals occur in decreasing order, so summing over ordered compositions is exhaustive. The inversion product within a full block of length $m$ is $1/v_m$ after taking residues. Removing the inversions within each run restores its $v_d$. The rational seam is $-(d+e)$. The roots crossing the end cut telescope to $\lambda(x-k)/\lambda(x)$. These calculations give the two $B$ factors, including the negative middle term at rank three.

2. **Shift estimate, §2.** Center the order-one Hadamard product at $1/2$ and pair opposite roots before using conjugation. Evenness removes the linear exponential. A possible central zero supplies an even power. For shift $b\ge1$, $u=\Re x-1/2$ and $v=u-b$, the paired square-modulus difference has factors $u^2-v^2$ and $u^2+v^2+2y^2-2e^2$, with $|e|<1/2$. The latter is positive since $u^2+v^2\ge b^2/2$. This proves the bound without assuming a classical RH. Stirling gives decay on the positive real ray.

3. **Clearing poles and counting zeros, §§4–5.** Within a summand, the three possible sets of poles are disjoint. At each interior integer the two residue sums cancel by interchanging the two sides of the symmetric kernel $1/(d+e-1)$. For even $n=2r$ the half residue at $r$ is the negative integral of a nonzero polynomial square. Multiplication by $D'_{2r}(r)=(-1)^r(r!)^2$ gives the claimed central sign. For the reflected quotient, common boundary zeros have equal orders by reality. The finite Blaschke product removes interior poles with multiplicities. The uniform degree gap controls the large half-circles, and the maximum principle bounds the corrected quotient by one. Rouché for $|\tau|<1$ and a limit on disjoint disks give the weak inequality at $|\tau|=1$. Real-ray decay excludes an identically vanishing limit. The forced interior integers already consume the entire allowance on the right. A zero of the meromorphic period there would add multiplicity, including at an integer where the clearing polynomial vanishes.

4. **Comparison lines and infinite ranges, §§5–8 and Appendix A.** The bounds for rational factors take the larger of one and the real-axis ratio. The largest half-shift stays within the shift lemma even on the left displaced line. At even rank the two model counts differ by one. Strict comparison on the real left endpoint and the central square put that zero strictly to the left of the center. At rank three the auxiliary line at one gives a sufficient upper bound. The separate rank-two argument uses the strict shift estimate. The exact initial rows through 31, log-convex split estimate, doubling for $j\ge32$ and rank-128 base inequality close the rank induction. The positive comparisons at ranks 29–127 were also rerun. In the discriminant bound the power is $-ij/2$ and only one factor of $L(1,\chi)$ remains. [Ramaré, Corollary 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83550) gives the stated parity constants. Differentiating the envelope shows it decreases for $q\ge8$, so the checks at 4096 and 2048 cover the respective infinite tails.

5. **Inheritance, §§11–13.** For a Galois extension the [Aramata–Brauer theorem, §5.1](https://arxiv.org/pdf/2012.14422) cancels the nontrivial denominator zeros in the quotient of entire completed factors. The real logarithmic derivative is nonnegative on $[1,\infty)$ by the centered zero product. Normalization fixes the value at one. Pairing index $h$ with $j+h$ leaves the extra denominator factor at $j+1$. Thus each split ratio decreases, and induction transfers the positive recurrence and the rank-three auxiliary test. Signed grouped estimates and contour counts are never transferred. The 138 exceptional quadratic inputs give respectively 266 planes, 40 three-dimensional spaces and zero four-dimensional spaces under both squareclass multiplication and prime-valuation XOR. Every larger space contains a four-dimensional subspace. [Abelian zeta factorization, Theorem 19.15](https://math.mit.edu/classes/18.785/2021fa/LectureNotes19.pdf) supplies the character products for the residual fields.

6. **Contour argument, §§9 and 13.** Dividing by the leading power shows the exterior inequality persists for all larger radii. The shifted gamma ratios use the correct signature, including the half power of $\pi$ over the rational field. An accepted box is convex and avoids the origin, so its argument variation between endpoints uses the principal branch of the ratio. The upper path goes from $R$ to $R+iR$, then to $iR$ and to zero. Reversed conjugation doubles the increment, so division by $\pi$ counts a full winding. An interval containing a unique integer determines the count. The saved reports summarize the subdivisions. Full replay recomputes each continuous image enclosure.

### Independent checks on the quadratic inputs

The [input audit](check_inputs.py) compares every residue of every character to the Kronecker symbol via an odd Jacobi symbol and the factor at two. For an independent evaluation at one write $q=|D|$ and $\chi=\chi_D$. The finite Fourier transform of a primitive quadratic character has Gauss sum $\sqrt D$ with nonnegative imaginary part. Expanding $-\log(1-r e^{2\pi i a/q})$ for $0<r<1$, summing against $\chi(a)$ and taking $r\uparrow1$ gives

$$
L(1,\chi)=
\begin{cases}
-2q^{-1/2}\sum_{1\le a<q/2}\chi(a)\log(2\sin(\pi a/q)),&D>0,\\
-\pi q^{-3/2}\sum_{a=1}^q a\chi(a),&D<0.
\end{cases}
$$

For even characters the equal terms pair. For odd characters the constant term of the argument cancels by the zero character sum. The independent enclosures overlap all 1,873 stored values. These checks use the same ball arithmetic library as the main verifier.

## Width two over the rationals

The [width-two paper](../width-two/weng_width_two_counterexamples.pdf) uses $x=s_{\rm KKS}+n$. I checked the surviving Weyl terms against [Ki–Komori–Suzuki, Definitions 2.2–2.5](https://arxiv.org/pdf/1011.4583) and the [functional equation convention](https://arxiv.org/pdf/1011.4582). The two crossing-root chains have heights with multiplicities $1,2,\ldots,2,1$. Telescoping clears the variable denominators with $\Lambda(x-1)\Lambda(x)$, and the longest permutation needs both. Its Levi factors require $v_{n-2}\Lambda(2)$. The swap of the outer compositions and reversal of the middle one give reflection.

For a descending adjacent final pair the preimages are $n,n-1$. Subtracting one from their root difference gives $-2$, hence $C_0=-1/2$. The consecutive ascent instead leaves $\Lambda(2)=\pi/6$. The five one-run terms therefore include the dominant expression

$$
g(\delta)=-\frac{\pi}{6\delta}+\frac{1}{2(\delta-1)},\qquad \delta=n-x.
$$

The other compositions lose at most two seam factors, costing at most $m^2$ for $m=n-2$. The number of two- or three-block splits is at most $n^2$. Four rational denominators and four factors from converting the two completed kernels contribute at most $\epsilon^{-8}$, with $\epsilon=1/8$. The resulting error bound starts below $2^{-105}$ at $n=256$ and decreases by the growth comparison. The remaining one-run errors are below $2^{-306}$ and $2^{-612}$. Their sum with the composition error is smaller than the two strict sign margins. The intervals contain no integers and the discarded normalizer is positive. Hence continuity gives actual real zeros of the completed period. Uniform convergence and the unique zero of $g$ on the compact interval imply $n-r_n\to\pi/(\pi-3)$.

The [independent evaluation](independent_width.py) avoids the first/last-part matrix by deleting the last part $d$ of the middle composition. Its former seam contributes $1/(-d-e)$ for preceding part $e$. Thus for $j>0$,

$$
C_j(U,V)=\frac{v_j}{(U-j)(V-j)}+
\sum_{d=1}^{j-1}\frac{v_d C_{j-d}(U,-d)}{V-d}.
$$

This implementation evaluates the unscaled sums and uses the gamma and zeta functions directly even at negative nonintegral arguments. At 512 bits the full values overlap their reflections and both archived normalized enclosures at rank 64. The same recurrence confirms the supplementary pairs at ranks 96 and 128. The [six enclosures](width_evaluations.txt) were rounded outward for display. The all-large-rank proof is independent of this calculation. The weak RH in [Ki–Komori–Suzuki, Theorem 1.1](https://arxiv.org/pdf/1011.4583) permits finitely many exceptions at each fixed rank. We infer neither a first exceptional rank nor simplicity or uniqueness.
