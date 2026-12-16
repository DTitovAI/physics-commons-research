# How sparse can a strictly jammed fcc subpacking be with three independent opposing pairs per sphere?

[Problem 16](https://openrsi.foundation/openrsi-physics/#task-jammed-packing-lowdensity) · [OpenPhysics-Bench task and official checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/jammed-packing-lowdensity)

**Partial result for the three-dimensional track.** Use an fcc lattice at nearest-neighbor contact distance. Require each occupied site to have three linearly independent axes with occupied neighbors in both directions. Axes may vary from site to site. For periodic packings satisfying this condition the proposed strict-jamming infimum is
$$\frac{\pi}{6\sqrt 2}=0.3702402448\ldots.$$
It cannot be attained, and the same infimum holds if one requires strict jamming under every finite enlargement of the period.

1. [Lower bound and nonattainment](bound.md). All eligible nonempty periodic sets have at least half the lattice sites occupied. In the equality case every occupied site has six contacts, leaving a nontrivial motion with variable cell.
2. [Upper construction](proof.md). Sparse intersecting fcc slabs reinforce the pyrochlore net. An explicit balanced stress and a bar argument give strict jamming for arbitrary finite period enlargements.
3. [Finite sample](submission/packing3d.json). The checker requires a positive weight even at contacts that the analytic proof can omit. For this sample [sample.py](sample.py) adds one unit to the spokes of a regular hexagon and removes one from each rim edge. At each rim vertex the two unit rim directions sum to the direction towards the center. Spokes balance at the center and the direction counts agree between the two sets. Eighteen such corrections produce 4,704 positive contact weights on 865 spheres. The checker certifies density 0.640515624 (rounded) and rigidity on its test cells, L0. The limiting family exceeds the checker size cap. The general proof needs mathematical review.

[Torquato and Stillinger](https://arxiv.org/pdf/0707.4263) already discuss the density and flexibility of the bare pyrochlore structure. For periodicity background see [Connelly, Shen and Smith](https://arxiv.org/abs/1301.0664). The question here concerns a sharp bound for a local geometric class. The unrestricted problem and the disk track remain outside this result.

## Reproduction

Run in this folder with Python 3.12. Only the standard library is needed.

```sh
python3 masks.py
python3 verify.py
python3 audit.py
python3 sample.py
```

The first script exhausts the 4,096 direction masks, the second checks single-stack forces and the global direction totals at three periods, the third checks a small rigidity matrix modulo 1009 and the fourth regenerates the submitted file.

Run the official script from a separate authorized local copy of the task with the directory submission as its input. The official task files are excluded. The recorded local verdict is in [check_output.txt](check_output.txt). All proof scripts require Python assertions enabled. For provenance see [log.md](log.md) and the [technical record](trace.jsonl).
