# The leading constant for universal noisy measurements

Denis Titov · Independent researcher · [PC-1742](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1742) · Partial result, written review requested

I obtain $v_d\sim(\log d)/d$ with leading coefficient **one** for the critical visibility of all POVMs on isotropic states. The ratio to the projective threshold tends to one. In every dimension covered by each bound the common-parent representation is exact. Equality in every finite dimension remains open here.

* [Proof of the asymptotic and nonasymptotic inequalities](proof.md). Condition on a single rare projection, apply a Gaussian product inequality to the projected frame and correct the clipped moments by bounded antisymmetric transfers. For example $1024 v_{1024}>1.55$ and $10^6v_{10^6}>5.65$.
* [A second bound](planes.md). A dual proof of the prior qutrit result and a rank-three cutoff give $v_4\ge 10132057/31624560=0.32038570\ldots$ compared with $112/405$ from the rank-two cutoff. No qutrit result is assumed in the asymptotic proof.

## Sources and distinction

[Kotowski and Oszmaniec, Proposition 5](https://arxiv.org/abs/2501.09339) prove the logarithmic order with a factor $0.02$ times the projective value. The fixed positive factor and the question of dropping it are explicit there. [Wang, #828](https://github.com/OpenRSI-Foundation/physics-commons/issues/828) gives a complementary finite bound, whose [integration script](https://github.com/vexpaer/justsomepaper/blob/6ea30a5bac443dcbb4a95cad4dcc8924226903ff/papers/n21-povm-subspace-bounds/verify_n21_subspace_lhs.py) I consulted. The finite complement here uses the three-dimensional model of [Ruddiman](https://github.com/JacobRuddiman/qutrit-iso-steering/blob/4333415b78f376b8a1aca5e74d3bb0162cc62c84/paper/paper.tex), including its pair weights, tilt and birth rule. The qutrit threshold is his result. The dual soft-maximum argument in [planes.md](planes.md) supplies a separate route to the input.

Other background checked includes [Zhang and Chitambar](https://arxiv.org/abs/2309.09960) and [Renner](https://arxiv.org/abs/2309.12290) for qubits, and [Zhang and Chen](https://arxiv.org/abs/2612.03902) on Werner states. The exact high-dimensional Werner result concerns another family. The [pairwise transfer in my PC-281 work](https://github.com/DTitovAI/physics-commons-research/blob/39b91c2c11d5ebe6c8913dfae6e6bbc445a72a2f/pc-281-sequential-split/split.md) motivated (4). No numerical constant from it is used here.

## Reproduction and scope

Run in the material directory with assertions enabled.

```sh
python3 -B check.py
python3 -B stress.py
```

The first is standard-library rational arithmetic. The second uses NumPy for floating-point frame tests and includes a separate exact beta-law evaluation. See [output](checks.txt). With Lean 4.35.0 and Mathlib run `lake env lean Repair.lean` in a suitably configured project. [Repair.lean](Repair.lean) verifies auxiliary algebra only. [Local report](lean-report.txt). The [official task checker](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) expects the full formal equality. The [raw verdict](check_output.txt) reflects the absence of such a file. Please assess the written claims and priority independently.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS). OpenAI Codex assisted with mathematical development, checking and writing.
