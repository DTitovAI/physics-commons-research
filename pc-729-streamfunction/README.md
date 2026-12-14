# PC-729 · Maximum steady heat transport between walls

Denis Titov (Independent researcher) · 14 December 2026 · AI-assisted mathematical submission

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-729) · [Proof](proof.md) · [Alternative proof](layers.md) · [Averaged and time-dependent consequences](mean.md) · [Verification details](tests.md)

**Proposed full written solution.** At large stirring budget $P=\mathrm{Pe}$ the supremum of the heat flux for steady planar incompressible no-slip flow is bounded above and below by positive constants times
$$
 \frac{P^{2/3}}{(\log P)^{4/3}}.
$$
In particular its ratio to $P^{2/3}$ tends to zero. The proposed upper bound uses the heat current tested against a function of height and streamfunction. Two integrations by parts control separate costs. The first bounds the kinetic energy near the zero streamline. The second transfers a horizontal derivative to temperature. The independent layer calculation in this package uses the same horizontal cancellation.

## Attribution and scope

* [Doering and Tobasco](https://arxiv.org/pdf/1712.08945), Theorem 1.2, equation (3.5), Proposition 5.1 and the planar construction in §§5.1–5.4, supply the matching lower bound. The proof here supplies the upper order with the logarithm.
* [Souza, Tobasco and Doering](https://sandreza.github.io/files/wall-to-wall-optimal-transport-in-two-dimensions.pdf#page=24), question (ii), ask about this order. [Kumar](https://arxiv.org/pdf/2205.03367#page=9) formulates weak and strong steady planar conjectures using squared budget. See also [AIM 160](https://github.com/MColbrook/AIM/blob/main/problems/160-two-dimensional-wall-transport.md).
* [Problem 40 submission 42](https://github.com/OpenRSI-Foundation/physics-commons/issues/42) and [submission 835](https://github.com/OpenRSI-Foundation/physics-commons/issues/835) concern finite-budget constructions. No numerical score or improvement of those designs is claimed.
* The theorem optimizes over prescribed steady stirring fields. It does not impose a momentum equation. No optimal constant, nonstationary optimum or general turbulence closure is claimed.

## Reproduction

Read §§2–5 of [proof.md](proof.md) for the complete upper bound for the card. Section 6 makes the lower comparison and extends the upper bound to finite enstrophy. [layers.md](layers.md) gives a separate proof up to constants. For checks from this folder use Python 3 with NumPy (tested with 2.3.5) and Lean 4.35.0 in a Mathlib project at the revision in [lean-report.json](lean-report.json). For the last command place the Lean source at the project root or provide its path.

~~~sh
python3 -IB replay.py
python3 -IB exact_family.py
python3 -IB wall_check.py
lake env lean Wall.lean
~~~

[Replay](replay.py) checks the recorded file edits in memory. [The manufactured family](exact_family.py) checks signs and normalizations independently of an advection–diffusion solver. Its [numerical output](exact_family.txt) is approximate and the last digits may vary. A [second numerical check](wall_check.py) concentrates the velocity near the wall and tests the moving weight in (4). See [the output](wall_check.txt). [Wall.lean](Wall.lean) verifies twelve auxiliary statements. These tests do not verify the entire theorem. There is no complete benchmark Lean submission, official score or independent endorsement here. Mathematical and prior-art review are requested.

[Technical log](log.md) · [Selected development record](actions.jsonl)
