# Gaussian stress and limiting energy flux at exponent 1/3

Denis Titov (DTitovAI), independent researcher · [OpenPhysics-Bench Problem 59](https://openrsi.foundation/openrsi-physics/#task-frontier-onsager-endpoint)

**Partial result for mathematical review.** For the Gaussian filter a constrained covariance problem has an explicit sharp value. The uncorrected trace coefficient is $4/9$. For a distributionally equivalent flux, subtracting a determinant gives a coefficient $0.362089955684\ldots$ optimal within that algebraic family. Two scale tests force local energy conservation in the critical spatial Hölder class.

The [paper](proof.md) includes derivations, realizability, distributional passages, a critical shear example and source links. See also the [work log](log.md) and [selected verification events](trace/trajectory.jsonl).

## Reproduction

Run from this directory with Python 3.9 or later, standard library only.

~~~sh
python3 -I -B verify.py
python3 -I -B trace/replay.py
~~~

Compare [the saved output](verification.txt). The finite grids and matrix tests supplement the analytic arguments.

With Lean 4.35.0 and Mathlib at commit 56a005855ea17e0b0958f73ec801ae140b0a1679, run from a built Mathlib project

~~~sh
lake env lean /path/to/Flux.lean
~~~

[Flux.lean](Flux.lean) checks nine algebraic lemmas, including the exact constrained maximum over diagonal entries, the nonnegative deficit formula, the two branches and their joint bound conditional on inequality (8). See the [recorded local output and axiom lists](lean-check.json).

The [official challenge](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-onsager-endpoint) asks for a complete Lean proof of unconditional conservation or a dissipative example. Neither is given. No official submission file or checker verdict is presented. We used public sources and local tools only.

Written with assistance from OpenAI Codex (GPT-6).
