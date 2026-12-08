# Reproduction and provenance

The audit covered the three original manuscripts and their computational evidence. All three standalone LaTeX sources rebuilt with shell escape disabled, yielding 18, 22 and 14 pages for the quadratic, multiquadratic and width-two papers respectively. The papers date from 5 December 2026. The numerical audit used CPython 3.13.18, python-flint 0.9.0 with FLINT 3.6.0 and SymPy 1.14.0. Ball arithmetic, the special-function implementations, the Python runtime and the stated analytic inputs form the trust assumptions. The finite symbolic checks test the derivations at small matrix sizes. The proofs supply the general identities.

## Preserving fresh outputs

The root driver uses temporary files. To keep fresh end-parabolic numerical records, run the following from the root with the dependencies installed.

```sh
python end-parabolic/verify_multiquadratic.py --full-quadratic --workers 8
python width-two/verify.py --full
python audit/check_inputs.py
python audit/independent_width.py --additional
```

Fresh end-parabolic records go under `end-parabolic/reproduced/`, including the quadratic branch in `quadratic_reproduced/`. Width-two results go under `width-two/verification_replay/`. Some original scripts also refresh adjacent reports, so a disposable checkout is convenient. To check just the end-parabolic records, use `python end-parabolic/verify_multiquadratic.py --audit-saved`. To check the distribution alone on Linux, run `sha256sum -c SHA256SUMS`.

### What counts as a passing check

- Every bounded field has exactly one decision for each rank 3 through 28. The real comparison at each required line must be strictly below one. A failed comparison generates a contour obligation.
- Each contour must have a positive leading coefficient, a power-of-two exterior radius, zero-free images of all accepted boundary segments and exactly one integer in the winding enclosure. That integer must equal $\lfloor(n-1)/2\rfloor$. The files retain aggregate counts and intervals. Regeneration checks every segment again.
- Rank 29 through 127 uses positive comparisons over the rationals. The uniform rank induction starts at 128. The two quadratic discriminant envelopes each cover 26 ranks. The two exact enumerations must produce the same squareclass lists.
- The width-two checks include 48 rational assertions for the large-rank estimates, full rank-64 evaluations at 384 and 768 bits, direct Weyl identities for sizes 4–8 and ten comparisons against those identities. The second recurrence also checks the reflected values. An interval crossing a pole could not certify a zero by a sign change. Both sign intervals here lie strictly between consecutive integers.

### Evidence map

- [Quadratic comparisons and contours](../end-parabolic/prior_proof/quadratic_weng_all_rank/verification/) include the rational rank bounds, exact initial estimates and discriminant envelopes.
- [Candidate lists](../end-parabolic/multiquadratic_reduction/candidate_spaces.json) and [independent enumeration](../end-parabolic/multiquadratic_proof/independent_reduction_audit.json) record the exhaustive reduction. The earlier proposal in that directory describes the state before the extension was computed.
- [Extension comparisons](../end-parabolic/multiquadratic_proof/comparisons/) include a rational subdirectory. The [contour manifest](../end-parabolic/multiquadratic_proof/contours/contour_manifest.json) gives the other two contour branches and their source digests.
- [Width-two evidence](../width-two/) retains the original mathematics and numerical evidence. The distribution removes the internal reviewer path, trims trailing whitespace and refreshes file hashes. Its pre-packaging log predates its file manifest. The new replay checked all 43 entries in that manifest.

## Recovery

The following SHA-256 digests identify the original downloads. The quadratic archive inside the multiquadratic package matched the separate download. The preliminary squareclass files also matched. The repository uses one shared quadratic evaluator and reads the expanded comparison records directly. It omits duplicate archives, repeated output trees, intermediate build files and Python bytecode.

| Recovered file | SHA-256 |
|---|---|
| quadratic_weng_all_rank_certificates.zip | `b8005b18319e36ec0f795a0cc0eaa17bfe2c9dfb7b6ba8c873c5820049517463` |
| multiquadratic_next_family.zip | `5969f12bf9cd92a85826a73f89bd68486b998d03fc75f859f3d2a50d708fc535` |
| multiquadratic_weng_all_rank_certificates.zip | `9f430f211fa1625e5894eb004522e6ab246bdcb0a5d89d5eb166ae3bd347a0e7` |
| weng_width_two_counterexamples_certificates.zip | `f3642fa86b452fa6223b31d9689c256c202aefc9515e4fad63d799c419691f85` |

The fresh quadratic comparison passes agreed with one another after omitting elapsed times. Some archived decimal upper endpoints differed from the regenerated values. All field identities, ranks, methods, comparison lines, pass decisions and contour obligations agreed. The regenerated records here omit elapsed times. Different runtimes can also change the order of completed contour tasks. Compare keyed mathematical outcomes and rigorous bounds when reproducing the work.
