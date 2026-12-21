# Scope and internal checks for PC-674

## Comparison with the question and other results

* [Public statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-674), [AIM problem 165](https://github.com/MColbrook/AIM/blob/main/problems/165-stationary-noncolliding-billiards.md), [Benjamini and Shamov, v1](https://arxiv.org/abs/2605.23575v1) and [Benjamini, Shamov and Weiss, v2](https://arxiv.org/html/2605.23575v2), Section 1, Theorem 2.2 and Corollary 2.4. A deterministic lattice of avoiding trajectories need not have the statistical symmetries used here.
* [Soga, #105](https://github.com/OpenRSI-Foundation/physics-commons/issues/105), [proof](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc674/proof.md), retrieved blob 66620d14149b78bf2eeffb3e79b6b6459c22b4c3. The marked exterior supplies a null set of velocities, with singularity results and a lower bound on two-window dependence. We also exploit moving observers, here through a joint spectral multiplicity bound for the fluctuating counts.
* [Titov, #962](https://github.com/OpenRSI-Foundation/physics-commons/issues/962), [proof](https://github.com/DTitovAI/physics-commons-research/blob/021b819426211e8d1cfcf7bdf4bd7fe86c7749f3/pc-674-sparse-velocities/proof.md). Countability holds for general speeds even with sparse sector data. We use the tagged-flow argument on a conditional joining. The stronger finite-mean list uses a speed atom and full speed-specific marked exterior data, with arbitrary bounded deletions. No assumption of spatial mixing is used.

The result concerns a population of positive intensity at an exact speed. It covers the single-speed case. A continuous speed distribution may give zero intensity to every speed circle. The proof does not establish that the required gas exists or that it cannot exist.

## Attempts to invalidate the proof

1. At zero spatial frequency the overlap argument would fail. Ergodicity under all translations removes this subspace after centering. Strong continuity follows on the bounded-speed configuration support. Even with the literal invariant-event convention, a vector fixed in $L^2$ has an invariant version: its translates as a function of spatial shift are almost everywhere constant for almost every configuration by Fubini. This property, and the essential constant when it holds, are invariant under every shift. Assign a constant on the exceptional set.
2. Closed neighboring arcs with shared endpoints could double count a tangent. Use finite arc families with gaps first, before taking any mesh limit. The zero-intensity endpoints and deterministic packing bound justify removing those gaps. With repeated velocities the final diagonal reduction in (3) could fail. For an annulus even nonzero frequencies can select more than two velocities.
3. The probability in (7) is exact for the proposed obstructing disk because a window of diameter less than one contains at most one disk. The far annulus ensures exclusion of the disk itself. No conditional intensity outside that window is used.
4. There is no deterministic bound asserted on the number of retained arcs in each successive annulus. Fatou bounds the expected cardinality of a **fixed** compact feasible set via arbitrarily fine covers. Monotone convergence then passes to the completed tail. The same construction can use speed-$s$ data alone. Spatial ergodicity permits a random tail whose events transform under shifts.
5. Two conditionally independent samples need not agree outside any ball. The common objects are the countably many tail lists. Each chosen tag belongs to a common list with slack. The second configuration has only finitely many possible exceptions to the required clearance, with a separate exit time for every unequal velocity. The tagged Campbell calculation uses the advanced spatial window and preserves the Palm law. Equal-velocity cross pairs are excluded from the assertion.

## Programs

[check.py](check.py) checks line multiplicity on 94 rational velocities and 168 nonzero wave vectors, a zero-mode control, 972 rational moving-strip tests, angular quadrature and a ceiling bound, and escape for 80 distinct velocities approaching the tag velocity. These tests do not establish convergence, the stationary coupling or existence of a gas. Independent mathematical review is requested for the spectral reduction and the conditional joining.

The [registered Lean verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-000674/tests/verifier/check.py) targets the affirmative existence theorem. Running it on the written partial result gave the following output.

```json
{"valid": false, "level": null, "milestone": null, "score": null, "message": "missing submission/Solution.lean"}
```
