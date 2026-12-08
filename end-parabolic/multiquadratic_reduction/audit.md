# Independent audit of the multiquadratic reduction pilot

This note records an internal independent audit of the finite reduction.
It is conditional on the prior quadratic proof framework and its rigorous
arithmetic certificates. It is not a completed proof for the remaining
multiquadratic fields, an external review, or a proof-assistant verification.
No new multiquadratic comparison or contour certificates were run.

## Source and extraction checks

The audited source was the restored archive
`prior_proof/quadratic_weng_all_rank_certificates.zip`, specifically
`quadratic_weng_all_rank/verification/quadratic_comparisons_verified.jsonl`.
The auditor did not independently check the archive digest.

The archive contains 1,873 distinct quadratic-field records. For each record,
the auditor checked that the rank list consists of exactly the integers
3 through 28.

A record was classified as transferable when every rank passed, every
accepted rank at least four used the `positive` method, and rank three used
the successful `rank_three_line_one` method. The resulting partition is:

- 1,735 transferable quadratic fields;
- 138 remaining quadratic fields, denoted by B;
- maximum absolute discriminant in B: 721.

For the 1,735 transferable fields, the auditor checked 67,665 stored
comparison bounds using exact rational arithmetic. For a stored midpoint
and radius, the upper endpoint was their exact rational sum; a plain
decimal was interpreted as the stored upper bound. Every resulting upper
endpoint was strictly less than one. These checks inspect the recorded
certificates; they do not independently rerun their special-function
enclosures.

## Independent exhaustive squareclass enumeration

The auditor independently converted each fundamental discriminant D in B
to its signed squarefree radicand d: d=D when D is 1 modulo 4, and d=D/4
otherwise. Squareclasses were multiplied by the exact integer formula

    a * b = a b / gcd(|a|, |b|)^2.

Every two-dimensional space was generated from a pair of distinct
nonidentity classes, retaining it only when its third nonidentity class
also belonged to B. Each resulting space was then extended by every class
outside it, retaining an extension only when every new nonidentity class
belonged to B. Repeating this operation gave:

| Dimension over F_2 | Number of spaces |
| --- | ---: |
| 1 | 138 |
| 2 | 266 |
| 3 | 40 |
| 4 | 0 |

After converting the classes back to fundamental discriminants, the
dimension-one, dimension-two, and dimension-three sets agreed exactly with
`multiquadratic_candidate_spaces.json`, including equality of the complete
sets rather than only their counts. The extension procedure is exhaustive:
every space of the next dimension contains a space of the previous
dimension. Absence of dimension-four spaces also excludes every larger
dimension with all nonidentity classes in B.

## Mathematical scope of the transfer

For a Galois extension K/F, the normalized completed quotient

    Theta(s) = (Lambda_K(s)/rho_K) / (Lambda_F(s)/rho_F)

is entire by Aramata--Brauer, has order at most one, is real and symmetric
under s -> 1-s, has its zeros in the classical open critical strip, and
satisfies Theta(1)=1. The centered Hadamard argument used in the prior
framework makes Theta nondecreasing and at least one on [1,infinity).
Consequently the composition split ratios satisfy r_K(i,j)<=r_F(i,j).

The positive row recurrence and positive comparison error are increasing
in those split ratios. A successful positive comparison over F therefore
transfers to K on the same vertical line or pair of lines, with the same
displacement. The rank-three shortcut transfers separately through
lambda_K(2)>=lambda_F(2).

This inference does not transfer grouped signed-coefficient comparisons or
contour counts. The definition of B deliberately retains every quadratic
field requiring either of those methods in a relevant rank.

## What the pilot establishes

Within the prior proof framework, any multiquadratic field possessing a
quadratic subfield outside B inherits the needed positive comparisons.
The previously certified quadratic discriminant tails cover quadratic
fields outside the archived finite range. Every multiquadratic field of
degree at least 16 has such a subfield, by the dimension-four enumeration.

The only new fields left by this reduction are 266 biquadratic fields and
40 fields of degree eight: 306 explicit candidates. The pilot does not
certify their remaining ranks. Completing those comparisons or contours
is additional work.
