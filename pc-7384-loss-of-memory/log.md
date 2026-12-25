# PC-7384 work log

25 December 2026, UTC. Times below are minute-level labels.

- 10:30–10:33. Found Kuang's related PC-12566 submission while checking the torus threshold problem. Read the versioned proof. The zero-departure special case of the punctured-torus estimate bounds the probability of missing a target. Identified the need to permit arbitrary multiplicities in the common background.
- 10:37–10:38. Checked coverage of prior slow-phase results and the two wired estimates. Wrote the avoidance comparison and the extension of the marked-location argument. Corrected the citation for arXiv:2203.02476 and used the edge-drop argument for hitting times.
- 10:38. Ran python3 -I -B pc-7384/check.py with exact transition equations. All 163 marked-location checks passed, including 89 with repetitions in the background.
- 10:39–10:41. Rechecked submission bodies and the full-law quantifiers. The supplementary test stress7384.py checked 2,000 histories with the target deferred. It reached the target before background stabilization in 1,317 cases and confirmed equality at that moment. See the technical excerpt and review.md.

Run python3 -I -B check.py here for checks.txt. The selective record of technical calls, outputs, sources, tests, notes and file snapshots is not a complete session export.
