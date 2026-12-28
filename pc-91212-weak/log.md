# Technical log · PC-91212 · 2026-12-28 UTC

Selected events from the development and checks. Intermediate statements can be superseded by the [proof](proof.md). The [technical selection](trace.jsonl) includes test inputs and outputs. Some searches, commands, attempts, edits and intermediate outputs are omitted. The selected record starts with the weak-signal follow-up. Earlier work on phase loss and the failing one-row relaxation is summarized in Appendix B of the proof.

- 16:05:14 UTC · Target an exact neighbourhood of small total displacement, including simultaneous homodyne and finite covariance optima. Test a dimension-independent normal slice for a symmetric matrix with frozen upper singular values. The three possible clusters require a separate argument.
- 16:07:03 UTC · Source record · https://arxiv.org/abs/2512.20534
- 16:07:03 UTC · Source record · https://openrsi.foundation/openrsi-physics/commons/p/PC-091212/
- 16:07:03 UTC · Source record · https://raw.githubusercontent.com/DTitovAI/physics-commons-research/2ccdd12d51ecc397a4c5c5075c881e1adbe46299/pc-91212/proof.md
- 16:07:03 UTC · Source record · https://raw.githubusercontent.com/LUOLINGc325/EDGE-Public/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md
- 16:07:03 UTC · Source record · https://raw.githubusercontent.com/hmyuuu/OP/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md
- 16:07:03 UTC · Source record · https://raw.githubusercontent.com/sultan11th/physics-commons-research/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md
- 16:07:20 UTC · Use the exact two Frobenius penalties in Yu (2). Small total mean forces all Takagi radii near scalar dark optima and freezes any near the homodyne endpoint. Real orthogonal gauge can split the real part by limiting clusters. Schur complement at the maximal singular value solves for both diagonal homodyne blocks and the imaginary cross block. Need dimension-free Hessian stability, not just a Taylor expansion of order depending on the number of modes.
- 16:08:06 UTC · Classify scalar dark optima by the sign changes of the radius derivative. At a maximum the full loss bounds every radius uniformly and a positive boundary derivative forces exact saturation, including at the tie. Next control the second derivative of the dependent blocks in trace norm.
- 16:08:50 UTC · Use trace norm on second derivatives to control all differentiated traces with no dimension factor. Concavity forces invariance under the stabilizer of each displacement projection. In the three-block case reflect a lower endpoint group and compare the two stationarity equations. This yields a bound proportional to the excluded component and forces it to vanish. Two-mode comparison now applies.
- 16:09:18 UTC · Compared the public catalogue and GitHub issue titles and descriptions. Issue text matches — 11452, 11745, 12117, 12118. Issue 12117 concerns PC-91233 and only mentions PC-91212 in a timing note.
- 16:10:04 UTC · Recall the two-mode input with both positivity checks. At the traceless tie the explicit two-column row yields a positive second-order excess for the relaxed bound even though the true optimum is a product. Compare this coefficient to each separate optimizer, not just the unperturbed tie.
- 16:10:26 UTC · python3 -I -B check.py — exit 0
- 16:10:55 UTC · python3 -I -B crosscheck.py — exit 0
- 16:11:49 UTC · Internal counterexample checks. Use the reflected midpoint as an independent proof of the exact zero. Its covariance gain dominates the quadratic spectral shift at the displacement gap. Distinguish fixed total strength from fixed per-copy displacement.

## Final check

The final diagnostics reproduce [checks.txt](checks.txt). See the [internal review](review.md) for the main mathematical limitations. No external verification is claimed.
