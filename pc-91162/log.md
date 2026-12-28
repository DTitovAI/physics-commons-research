# Work log · PC-91162

**Revision notice.** The entries before the revision heading document the original investigation. Please use the [revised proof](proof.md) and the correction at the end of this log for the current claims.

27 December 2026, times in UTC. These are recording times for selected steps of a shared two-problem investigation.

- [Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091162/) and status checked against the Physics Commons catalogue. No problem-specific verifier or input files were listed. The comparison of public titles and bodies included open and closed submissions. The initial draft comparison at 2026-12-27T14:33:03Z used 8629 entries. It found no prior same-number solution.
- Searches for the scaled reflector delay, blocking and a receiver of inverse facet-count width identified the proposal as the relevant prior work. The endpoint limits and coordinate identities are credited there. Priority has not been independently confirmed.
- Sources and comparison items — [Zhang and Cui, A narrow receiver and the cost of mirror blocking, especially Sections 4–5](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md).
- 2026-12-27T14:16:24+00:00 · Studied proposal 10408 and the accompanying note by Zhang and Cui, especially sections 4 and 5. Aim for a finite linear optimization in short viewing-angle cells. Test endpoint constraints for both rays, then reconstruct with strict clearance, a cut for low angles and an exact time budget.
- 2026-12-27T14:21:40+00:00 · Derived optical coordinates, uniform drift and endpoint polytope constraints. Bounded the number of same-label pieces by trimming the right endpoint. Defined the finite linear program.
- 2026-12-27T14:22:28+00:00 · Completed the two inequalities. Checked the common shift count, cell guards and low-strip rearrangement. Closed product clearance for high rays is stronger than the interior-launch requirement.
- 2026-12-27T14:29:27+00:00 · Verified rational pattern constraints and samples of parameter slack. Built exact parabolic graphs for a drift-dependent pair and tested the geometry numerically including the later endpoints. Suppressing the drift causes a hit.
- 2026-12-27T14:32:46+00:00 · Final checks of endpoint quantifiers, time conversion and nonnegative cost accounting. Completed the initial proof and internal review.
- Reproduced the examples with python3 -I -B check.py and python3 -I -B crosscheck.py. [Output](checks.txt). The first script checks local rational inequalities and vertex enumeration. The second uses physical parabolas with a counterexample to dropping drift. Neither evaluates a full precision mesh.
- [Internal review](review.md) includes attempted counterexamples to steps of the argument. These are internal checks. Independent review remains pending.
- OpenAI Codex (GPT-6) assisted in derivation, drafting and verification. The [technical record](trace.jsonl) is a selection. It contains superseded drafts as well as final files and omits some actions, searches, intermediate edits and outputs. Use the files listed in the manifest for the final proof and tests. Personal information and local environment identifiers are excluded.

## Additional results following the comparison

- 2026-12-27T14:36:54Z · A repeat comparison found [Qingyun Qian, submission 10724](https://github.com/OpenRSI-Foundation/physics-commons/issues/10724). Its submission time was 2026-12-27T14:35:19Z. Our §§1–7 had been drafted locally and had not been posted. The two solutions have substantial overlap in the main result and method.
- 2026-12-27T14:38:01.710319+00:00 · Checked [Qian, A computable critical-width limit for segmented reflectors](https://github.com/QingyunQian/OpenProblemHunter/blob/b012c94bc280fdfd29bbd4004260cc477346e12a/problems/PC-091162-solution/proof.md) and accompanying materials. Qian gives a tolerance for approximation of the limit and recovers physical layouts for sufficiently large facet counts. Our §8 supplies an explicit threshold. The construction here uses endpoint polytopes and a sorted completion below a cut. Qian also obtains continuity and monotonicity. Our §9 varies the count constraint in a fixed program to prove convexity.
- 2026-12-27T14:44:01Z · Checked the public problem statement, catalogue, rules and 8634 open or closed submission and proposal records. The other identifier match mentions the number in a timing disclosure for an unrelated result. No further matching solution was found in these records.
- 2026-12-27T14:45:17+00:00 · Recorded the extension and internal checks. Bound the support of an optimal vertex and the mass per column, account for errors before both limits, and recover with a variable normalized facet count. The last section combines the rate and shape results with the benchmark estimates. The attached checks include the large-budget negative control discussed in the internal review.

## Revision of 2026-12-28 UTC

**Revised scope.** The original question concerns $\lambda>0$. The endpoint used in the quantitative extension is corrected in §10. The point value previously imported from the proposal and its lower bound are withdrawn. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10727#issuecomment-8137293910).

Define $F(0)=\lim_N J_N(0)$. The corrected §10 uses viewing ranges on each time prefix to prove $F(0)=\int_0^{\log 2}d(t)^2\,d[e^{-S(t)}(e^t-1)]\simeq0.19241309$ and $e^{-\lambda/2}F(0)\le F(\lambda)\le F(0)$. Hence the profile extends continuously to zero and is globally Lipschitz with constant $F(0)/2$. Strict decrease and the uniform $O(N^{-1/8})$ estimate on $0\le b\le1/4$ use the separate positive-width estimates from the end of §7 and §§8–13 of Zhang and Cui.

The original checks were rerun. The prior log and trace record earlier stages. The revised proof and scope supersede any incompatible statements there. The technical selection is incomplete. This revision is summarized in the present log.

### Additional checks on the revision

The sign of the earlier rearrangement fails a finite test. A grouped construction with 224 upper ranges and 32 lower ranges gives a cost in [0.1930384861274, 0.1930384861275]. The analytic prefix lower bound and matching sequence identify the limiting value. Integer root enclosures and the log-series tail give an independent numerical check of the integral. See [finite.py](finite.py) and [finite.txt](finite.txt).
