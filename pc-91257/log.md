# Technical log · PC-91257 · 2026-12-28 UTC

Selected events from the development and checks. Intermediate statements can be superseded by the [proof](proof.md). The [technical selection](trace.jsonl) includes test inputs and outputs. Some searches, commands, attempts, edits and intermediate outputs are omitted.

- 15:38:06 UTC · Problem and prior results checked against the founding catalogue, proposal 11253 (Zhang and Cui) and contribution 12127 (Sun). The target is the unweighted radial distance. The choice of scales uses the actual energy shifts from Coulomb and the first two resulting coefficient polynomials. A shell makes the derivative of V jump. Testing the fifth and sixth derivatives of squared solutions on either side should separate angular momentum and energy. The outstanding issue is quantitative control of the exact nonlinear constraints.
- 15:38:42 UTC · Estimates for two polynomials and the small core. The second application of the coefficient bound uses effective order N^(1/3). It allows a low-level cutoff of order N^(1/9).
- 15:39:21 UTC · Jumps through order six isolate G via 80-112. Compactly supported directions compensated by a reference near zero keep both moments. Choosing exp(-sqrt(m)) offsets absorbs every polynomial interpolation cost.
- 15:39:47 UTC · Continuously match all levels from m through N by a right inverse of the current derivative. Match m-1 levels on a sphere of that dimension. Keep the line crossing N in the error estimate.
- 15:41:48 UTC · Generated squared solution jets by a separate second-order recurrence, including the sixth derivative. All exact recoveries and compact potential identities passed.
- 15:52:43 UTC · Origin audit. The uniform radial density would give a logarithmically singular potential. Replaced it by density 3r^2. Off the support of perturbations positivity is immediate and on their support r >= h/2 gives the needed floor.
- 15:54:23 UTC · Compared the public catalogue and GitHub issue titles and descriptions. Earlier solution identifiers matched for this task — 12127.
- 15:56:12 UTC · Source record · https://arxiv.org/abs/1003.3706v1
- 15:56:12 UTC · Source record · https://arxiv.org/abs/1502.02276v2
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2204.03233v2
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2306.09026
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2402.06321
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2408.12385v3
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2501.05889v2
- 15:56:12 UTC · Source record · https://arxiv.org/abs/2509.26485
- 15:56:12 UTC · Source record · https://arxiv.org/abs/math-ph/9911033v1
- 15:56:12 UTC · Source record · https://journals.aps.org/prc/abstract/10.1103/PhysRevC.109.034309
- 15:56:12 UTC · Source record · https://openrsi.foundation/openrsi-physics/commons/p/PC-091257/
- 15:56:12 UTC · Source record · https://raw.githubusercontent.com/DavetheSlayer/physics-commons-solutions/29ca134e40f8ff06e3e84b69dafc3c04a856a970/pc-91257/proof.md
- 15:56:12 UTC · python3 -I -B check.py — exit 0
- 15:56:12 UTC · python3 -I -B crosscheck.py — exit 0
- 15:57:47 UTC · Moment audit. Two integrations by parts give 3 times the potential moment. Fixed the prefactor and checked it on a nonzero control, since the zero moment test alone cannot detect it. This does not change any corrected direction.
- 15:57:47 UTC · python3 -I -B check.py — exit 0
- 15:58:51 UTC · Rechecked pinned versions for the proposal and the preceding partial answer. Both match the copies used for comparison. Reproduced all local checks including a nonzero moment control.
- 15:58:51 UTC · Source record · https://raw.githubusercontent.com/DavetheSlayer/physics-commons-solutions/29ca134e40f8ff06e3e84b69dafc3c04a856a970/pc-91257/proof.md
- 15:58:51 UTC · Source record · https://raw.githubusercontent.com/DelicateNorman/circular-line-resolution/5fe6d76ebfa9dfa3d89954694cff74b70f536b8a/proof.md

## Final check

The final diagnostics reproduce [checks.txt](checks.txt). See the [internal review](review.md) for the main mathematical limitations. No external verification is claimed.
