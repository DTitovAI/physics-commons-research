# PC-952 · A divergent sum of comparison times for inviscid selection

Denis Titov (DTitovAI) · Independent researcher · 13 December 2026 · Assisted by OpenAI Codex

**Partial result for mathematical review.** For fixed initial data in the class of (1) the unforced three-dimensional vanishing-viscosity limit is unique. All Leray–Hopf choices converge strongly, even if the initial data also converge strongly to the prescribed datum. The written proof gives a finite tolerance for the viscosity and the initial perturbation. It also gives uniqueness in the energy-admissible Euler class here. The unrestricted [PC-952](https://openrsi.foundation/openrsi-physics/#commons/p/PC-952) remains open.

1. [The criterion](proof.md) compares successively coarser smooth fields. A single energy budget allows changes at arbitrary times. The useful lifespan of each comparison can go to zero while their sum diverges.
2. [The examples](cells.md) have moving compact three-dimensional vortices and finite kinetic energy, with no integrability above $L^2$. They fail the exponential approximation test in [equation (27)](https://arxiv.org/pdf/1909.06615) on every positive horizon. This is a separation between sufficient criteria.
3. [Research log](log.md), [verification status](check_output.txt) and [selected redacted events](trace.jsonl) describe the work and the limits of the checks.

## Reproduction

Run the following in this directory with Python 3.9 or later, standard library only.

~~~sh
python3 -I -B check.py
~~~

Compare [saved output](check.txt). This checks the schedule constants and signs in the differential identity on test profiles. For [Switch.lean](Switch.lean), run lake env lean with the absolute path of that file in a Mathlib checkout with the versions in [lean-check.json](lean-check.json). Seven scalar lemmas are formalized. No formal proof of the PDE statement is claimed.

## Related work

* [Bardos, Titi and Wiedemann](https://arxiv.org/abs/1208.2352) select the shear solution in a family with multiple energy-admissible Euler continuations. In this note the class itself has uniqueness under the energy bound.
* [Lanthaler, Mishra and Parés-Pulido](https://arxiv.org/pdf/1909.06615), Section 3, recall the exponential balls of Lions, used here for comparison. [Galeati](https://arxiv.org/abs/2604.14100) studies generic two-dimensional data. There is no density or genericity assertion here. The [forced 2D non-selection result](https://arxiv.org/abs/2507.19257) has different assumptions.
* [Gavrilov](https://arxiv.org/abs/1810.08020) supplies compact steady Euler fields. [Enciso, Peralta-Salas and Torres de Lizaur](https://arxiv.org/abs/2209.09812) and [Franzoi and Montalto](https://arxiv.org/abs/2312.10514) use localized Euler constructions for time-dependent motions. The present claim is the selection and separation estimate with the specified scale sequence.
* My [earlier PC-714 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/640) motivated certifying accuracy from restricted initial information. The present deterministic estimate uses a single weak energy budget throughout the switches.
