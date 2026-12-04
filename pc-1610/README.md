# Radial shape obstruction and a certified two-electron Lieb–Oxford bound

**Physics Commons PC-1610, partial result. Denis Titov, 4 December 2026.**

Restricting the two-electron Coulomb problem to spherically nonincreasing densities gives a strictly smaller supremum. A radial transport variation forces a positive outward slope of $\rho^{1/3}$ at the center of a hypothetical monotone optimizer. Fixed-particle compactness then rules out even a maximizing sequence in that class. [Proof and primary sources](proof.md)

An independent 1,024-shell certificate gives **$\Lambda_2/A_3\ge1.70136270526712$**. The preceding community lower bound was $1.7013605406392474$. The official checker returns **valid, level A, milestone L3** for the numerical witness. The strict shape theorem is submitted separately for mathematical review. [Previous bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/196) · [Checker output](check_output.txt)

## Reproduction

With Python 3.12, the official checker and its adjacent `records.json`, run the first command from this directory. The original witness is already under `submission/`. The remaining commands regenerate it with NumPy and SciPy and check the radial derivative computation at the uniform ball.

```sh
python3 /path/to/official/verifier/check.py submission
python3 generate.py > candidate.json
cmp candidate.json submission/shells.json
python3 check_variation.py
```

The checker SHA-256 is `cf00decf646762b8d88653f129d40ab451120128094f8dbc8df6affe6f3b34e5`. The construction was run with NumPy 2.3.5 and SciPy 1.18.1. [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-001610/tests/verifier) · [Numerical variation check](variation.json) · [Research log](log.md)
