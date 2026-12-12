# PC-965 · Intense vorticity and sub-half directional coherence

Denis Titov (DTitovAI) · Independent researcher · 13 December 2026 · Assisted by OpenAI Codex

[Full written argument](proof.md) · [Examples separating the assumptions](separation.md) · [Work log](log.md) · [Local tests](check.txt) · [Verification status](check_output.txt)

## Question and claim

[PC-965](https://openrsi.foundation/openrsi-physics/#commons/p/PC-965) asks whether a fixed exponent below one half can suffice in the specified whole-space, unit-viscosity problem. I propose **yes, one third suffices**. The proof allows the larger sine modulus $K[r\log(e/r)]^{1/3}$, tested only for close pairs where both vorticities exceed a fixed finite threshold. It assumes no smallness of $K$ and no extra integral hypothesis. It does require the geometric bound along the evolution. The optimal exponent and unconditional regularity remain outside the claim.

## Relation to earlier work

The [2002 half-power theorem](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-79.pdf) supplies the historical comparison. See the [2016 paper](https://arxiv.org/pdf/1604.08083), [2019 discussion](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-127.pdf) and [AIM 1046](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/1046-does-sub-half-holder-vorticity-alignment-improve-mixed-integrability.md) for the related mixed-integrability question. The public card here asks directly about smoothness. [Tao, Theorem 5.4](https://arxiv.org/pdf/1108.1165) gives the local strong theory used in the proof.

My [earlier PC-737 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/663) already implies the existence conclusion using alignment at all nonzero vorticities. [That proof](https://github.com/DTitovAI/physics-commons-research/blob/ec9a1dc5383725c683a669489731dbd07436cfbd/pc-737-coherent-flux/proof.md) relied on a divergence-free reorientation throughout each small chart. For the present theorem the axis can fail completely in weak regions. The new steps are to truncate the orientation, pay for both the interior divergence and boundary errors, and close the logarithmic loss by a comparison for the double logarithm of shifted enstrophy. The new claim therefore rests on relaxed hypotheses. No independent confirmation or literature priority is presumed.

## Reproduction

Run from this folder with assertions enabled.

~~~sh
python3 -I -B check.py
lake env lean Osgood.lean
~~~

The second command requires a Mathlib environment, with the exact local versions recorded in [lean-check.json](lean-check.json). The seven auxiliary lemmas cover scalar parts of the Hessian bound, boundary term, averaging, tube powers, absorption, logarithmic comparison and the fixed exponent. The Python checks use a divergence-free local chart with an actual negative divergence defect after clipping, and check scale factors. The local chart is a test of identities, with no assertion that it is itself a whole-space solution. Neither tool checks the entire mathematical proof. The [redacted trace](trace.jsonl) records selected reproducible operations in this interactive project.
