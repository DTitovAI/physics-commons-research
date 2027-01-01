# Technical record · PC-5394

**Revision notice.** The entries before the revision heading document the original investigation. Please use the [revised proof](proof.md) and the correction at the end of this log for the current claims.

The original entries below are in UTC on 2026-12-27. The revision is dated separately.

* 10:23–10:24. The catalog question specifies finite alphabets, the exact boundary and expert verification. The first comparison matched the statement and found no submission for this identifier. The sign of interaction information separates the elementary construction from the parity case.
* 10:25–10:26. The coloring model gives two rational polytopes. For the general case, replacing positive coefficients by their differences and a common height reduced the number of inputs. Testing a singular Jacobian alone would lose critical values. The construction uses tangential differentiation and a constant-rank argument. Polynomial ideal stabilization gives the constant-level guard.
* 10:27–10:28. Equal-mass permutation classes reduce the opposite-pair problem to two classes. The two-pair case uses rectangles with distinct labels in each row and column. A literature check identified the earlier two-party rationality result and the two-dimensional entropy work credited in the proof.
* 10:28–10:31. Wrote the general generator, coverage argument, arithmetic corners and two finite-grid series. Rechecked the signs using cyclic sums. Checked coverage separately by perturbing the height whenever it supplies an additional independent row.
* 10:31–10:33. Tested binary distributions and rational colorings. Added the two-size shortcut below one bit. Tested the interval inverse on a cube in seven variables, wrong-way rounding and loss of a budget. The [output](checks.txt) separates the examples from the symbolic proof.
* 10:34. The updated catalog and submission comparison found no identifier match among the 8,536 indexed records. Related title and body matches were on other problems. This is a check for possible overlap, without any claim of exhaustive priority.

The [selected records](trace.jsonl) include comparison data, technical notes, several developing versions of the proof, code and check outputs. The file is a partial technical selection. It omits some search steps, attempts, commands, edits and outputs. Personal details and local environment identifiers are excluded. The selection does not establish that a project's further evidence requirements have been met.

## Revision of 2026-12-28 UTC

**Revised scope.** Partial result for the three-dimensional faces containing the parity ray in §§6–8. A general explicit characterization of the entropic boundary remains open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10630#issuecomment-8134302634).

To see the limitation of §§3–5, use the reviewer's comparison $D_N(h)=\min_{p\ \mathrm{on}\ [N]^3}\max_J |H_J(p)-h_J|$. Continuity on the compact simplex makes the minimum attainable. Padding alphabets gives the exact equivalence between finite entropicity and $D_N(h)=0$ for some $N$. Simplex grids with the continuity bound in §7 approximate each minimum with vanishing known error. Differences of successive grid minima therefore give a series representation as well. A countable union with exact comparisons alone need not identify which finite support or which equality to test. The analytic presentation here is a reformulation. We make no general completeness claim for it.

The original checks were rerun. The prior log and trace record earlier stages. The revised proof and scope supersede any incompatible statements there. The technical selection is incomplete. This revision is summarized in the present log.

### Additional checks on the revision

Compared the general charts with the fixed-alphabet minimum suggested in the review. In the opposite-pair test, recomputed the joint law with a singleton and a binary group of weight 1/8. It realizes k = 1/8, L = 1 and B = 0.6685644431995964 bits as in (11). The general boundary question remains open.

## Revision · 1 January 2027 UTC

[Review #16949](https://github.com/OpenRSI-Foundation/physics-commons/issues/16949). The binary-addition test now points to (12). The separate class-size comparison still refers to (11). The computations and outputs are unchanged.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
