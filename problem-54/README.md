# Sharp E6 density bound for independently deformed four-dimensional lattice layers

[Physics Commons Problem 54](https://openrsi.foundation/openrsi-physics/#task-frontier-e6-packing) · Denis Titov · Independent researcher

[Proof](proof.md) · [Work log](log.md) · [Redacted activity record](trajectory.jsonl) · [Reference output](examples.txt) · [Official control output](check_output.txt)

At minimum distance $\sqrt{2}$ I prove the sharp upper density $\pi^3/(48\sqrt{3})$ for unions of full parallel layers $(x_i+\sqrt{u_i}\Lambda_i)\times\{p_i\}$ in $\mathbb R^4\oplus\mathbb R^2$, where each $\Lambda_i$ has shortest length $\sqrt{2}$ and covolume below $\sqrt5$, and $1\le u_i\le15/11$. Shapes, orientations, scales, offsets and planar locations can vary without a common lattice or periodicity. With periodic weighted projection I also characterize equality.

A deformation estimate couples the covering radius and covolume of each normalized layer. The projection then has weights and exclusion radii that vary by site. An inequality for the area of each planar Voronoi cell includes a linear correction in its side count. The planar graph bound cancels that correction up to boundary terms.

The analytic upper bound is the contribution for review. The local L2 verdict concerns only an independently constructed three-coset nonlattice equality example. The unrestricted problem remains open. No Lean proof, density improvement or frontier score is claimed.

## Reproduction

Tested with Python 3.12.14 and SymPy 1.14.0. Run from this directory with assertions enabled.

```sh
python3 verify.py
```

The exact checks cover 64 trace-one candidates, both cube parities, determinant and planar inequalities, and reconstruction of the three-coset example. The official checker verifies all required distances for the unit-ball example, giving A/L2 with score 0 and squared density ratio 1. None of these finite tests certifies the infinite-family upper bound.

The format-specific check requires the separately obtained [OpenPhysics-Bench package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-e6-packing). Run its unmodified `task/check.py` on [submission/](submission/) using `python3 /path/to/check.py submission`. Checker SHA-256 is `85d76d9e06724c433879a5555016841045fdb47e7ff2e788a1e4fd599088ce8d`. To regenerate the control from scratch use `python3 verify.py --write`. The verification command without `--write` checks the saved file against the reconstruction. Timing fields can vary.

## Sources and scope

* [Conway and Sloane](https://neilsloane.com/doc/BEST/Me194.pdf) give the classical low-dimensional fibering and coloring framework.
* [Salmon](https://arxiv.org/abs/2607.25254) studies packings fibered by translates of a fixed lattice and discusses the six-dimensional case.
* [Nebe and Sloane](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/perfect.html) list the two perfect forms in dimension four. The proof uses this classical classification.
* [Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373) give the unrestricted three-point bound for comparison.
* [OpenPhysics-Bench, OpenRSI Foundation (2026)](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-e6-packing) provides the official packing checker and problem specification.

This is a proposed result for review. The literature comparison is limited to the material cited here. No priority claim is made for the standard mathematical tools.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, code and exposition. Original text and data are released under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications and checking programs retain their respective terms.
