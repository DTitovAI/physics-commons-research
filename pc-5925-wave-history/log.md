# Technical development record

14 December 2026, UTC. The [action file](actions.jsonl) is a normalized selection of technical operations, including source digests, calculation notes, successive file edits, tests and reports. Times denote recording of each entry. Some summaries record preceding work. Local identifiers are omitted or marked inline. This is not a full session export.

* 14:25–14:28. Read the kinetic problem, related work on collisionless relaxation and correlation memory, and the earlier tagged-wave work. The earlier stationary test did not supply an evolution law.
* 14:32–14:35. Constructed the arcsine inversion giving a cosine potential. Used the two regular energy bands and their overlapping velocity ranges to classify reset equilibria. Worked out the correlation recursion, stationary-phase coefficients, possible frequency overlap, level-volume correction, and the second clock for erasure.
* 14:36. Compared time integrals on orbits with evolution of a tagged velocity using Jacobi addition. Tested backward trajectories by a separate integrator, Poisson normalization, and a discrete angular projection. The flux asymptotic at short times was poor. At time 1024 and the finer resolution the scaled squared errors were 0.185281148 and 1.927519127, versus 0.185493473 and 1.920695798 from the original unweighted calculation (superseded below).
* 14:38–14:39. Added Lean reductions and the unrolled history identity. Corrected a rewrite that had expanded the wrong sum. The final source compiled with no warnings.
* 14:42–14:45. Extended matching from the initial reading to arbitrary finite sets of times using finite jets. Separated continuous-time frequencies by the outer velocity of each orbit and handled zero frequency by support inversion. Added a noisy extrapolation estimate and tested the jet selection and rational interpolation independently.
* From 14:46. Compared the related submissions and comments and checked source links and reproducibility.

Commands from this directory are `python3 -IB check.py`, `python3 -IB windows.py`, `lake env lean Projection.lean` with the recorded Mathlib environment, and `python3 -IB replay.py`. No official checker score is claimed.

## Fourier weight correction

2026-12-14 18:39 UTC. Implemented the $1/|n|$ weight from Eq. (3) in the orbit calculation and retained the unweighted variance for comparison. The corrected linear targets are 0.185223735 and 1.918446290. For the new squared-velocity test the targets are 0.347886096 and 2.107007553. At time 1024 the 2048 to 3072 refinement of the quadratic excess in this new test failed the 0.3% criterion. Added 4096 and 5120 grids and retained both original tolerances. Both tests passed at their final resolutions. The respective maximum relative discrepancies of mean and flux against the targets are 0.473% and 1.938% (rounded up). See [regenerated output](checks.txt). The analytical formula is unchanged.
