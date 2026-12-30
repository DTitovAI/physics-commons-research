# Research log

30 December 2026, UTC. Recorded stages overlap.

* 12:18. Compared the public question, prior submissions and §4 of #12174. The former proof charged the disk around each bad point and each entire line crossing. Targeted one fewer power of the distance and tested the critical positive-mean log-periodic perturbation against the finite removal inequality.
* 12:19. Replaced near lattice energies by the double material integral. Kept the sign of the missing-area term. Used disk rigidity and a triangle orientation weight for the transition region. The sawtooth identity allows an extra log in the quadratic-volume error.
* 12:20–12:21. Added a separate steep-well proof with explicit constants so the existence example can be read independently of the Mie input. Replayed `python3 -I -B verify.py --audit`, `python3 -I -B bounds.py` and `python3 -I -B crosscheck.py` in the earlier [pressure comparison package](https://github.com/DTitovAI/physics-commons-research/tree/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse). The audit passed both profiles and both families, the scalar tests passed and the final run is diagnostic only. These checks concern the earlier input.
* 12:21–12:24. Wrote the comparison, pressure correction, disk estimate, explicit family and exclusion of every periodic limit. Compared the catalogue and open and closed submission bodies. The earlier preprint version of #12139 differed in attribution and scope text. The final links use the updated pinned version, checked against the local text.
* 12:25. Ran `python3 -IB check.py` locally. The output records 1,224 orientations, 102 along edges, 1,122 nonzero weighted corrections, 126 cutout identities and 2,265 square-crossing counts. See [the audit](audit.md) for the failure tests.
* Ran `python3 -I -B work/official/tasks/PC-006135/tests/verifier/check.py pack/pc-6135-transport` from the research root with the [registered program](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-006135). Output was `{"valid": false, "level": null, "milestone": null, "score": null, "message": "missing pack/pc-6135-transport/Solution.lean"}`. There is no Lean proof of the separate pure Lennard–Jones milestone here.

[Technical selection](trace.jsonl) includes UTC source and comparison events, intermediate mathematical notes, draft stages, test program and results. Some retrievals, commands, exploratory calculations and edits are omitted. Only the final files state the proposed theorem.

## Additional scope check, 30 December 2026 (UTC)

Rechecked the written family requirement and the earlier classes. The first-frequency example alone falls under the prior Gaussian test. Added the [single-well family](family.md) with second frequency, explicit amplitude, comparisons and quantitative contact bound. Replayed the earlier verify.py --audit at the pinned version. The added [interval test](contact.py) uses the same verified input at 60 decimal places and tests the local real-side slack in 128 boxes. It is not an independent replication of the earlier program. See [contact output](contact.txt) and [scalar bounds](tail.txt).

The appended records from 12:39 to 12:44 include the revised files and local runs. Earlier drafts and directory names above are historical. The current [reproduction instructions](README.md) and [registered verifier output](check_output.txt) supersede them. Repeated the checker command with pack-checked/pc-6135-transport as its argument. The registered formal target still has no Solution.lean in these materials. The additional record is selective and excludes exploratory steps. Local file paths are omitted.

At 12:47 UTC added §5 of the supplement. The dilation is fixed by a pressure zero. The inner cutoff in the comparison is exact on the separated configurations. Added scalar checks to tail.py and repeated the registered verifier with the same non-pass.
