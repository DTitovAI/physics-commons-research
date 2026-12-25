# PC-11496 work log

## Scope correction · 2026-12-25T20:17:39Z

Following [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/7543#issuecomment-8075005724), the claim is now partial. The previous series has been removed and (2) records the running bounds. Section 4 spells out how the strict grid test terminates even if the threshold is a grid point. The original finite checks were rerun, with the same 20 absorption laws and 340 atom comparisons. Earlier entries and technical snapshots document the original version.

## Original work

25 December 2026, UTC. Selected steps at minute resolution.

* 11:19–11:23. Matched the finite-rate question to the wired density theorem, the fixed upper deviation and determinant comparison. A bare large-volume limit gave no stopping certificate. Recorded the block tilt calculation. Switched to the lower bound with a spare site to minimize the dependencies.
* 11:27. Adapted exact finite-state elimination, compared two schedules and all two-block cuts. For rate 1/10 and length four, z=8 gave an upper certificate at 13/25. A short search at rate 3 did not improve on 1.
* 11:28. Wrote the series, proof of the equality of the two envelopes and uniform dyadic-cell algorithm. Checked the endpoint and equality cases.
* 11:33–11:34. Compared open and closed titles and bodies with the catalogue, added explicit assertions for the reported four-site example, and reproduced 340 atom checks and 20 laws. Continuity was already in the literature.

For local reproduction run python3 -I -B check.py in this directory. The trace is a selection of technical events in UTC. It includes intermediate snapshots. Use proof.md for the final version.
