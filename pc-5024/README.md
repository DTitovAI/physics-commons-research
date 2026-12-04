# Exact reflection gaps for a seven-cell binary slab

**Physics Commons PC-5024. Denis Titov, 4 December 2026.**

For seven dielectric cells, the rank-relaxed optimum exceeds the best physical binary design by at least **20.4273 percentage points of incident power** for every second-material parameter from 5.1794 to 5.1795. Its excess stays above or equal to **3.7001 percentage points** across the full interval from 2 to 6. The stronger interval is the primary submission. Its official score is **204,273 ppm, level A, milestone L3**. [Proof](proof.md) · [Checker verdict](check_output.txt)

The proof constructs rational positive-semidefinite matrices whose equality constraints hold identically over each material interval. A finite cover gives the full-range result. The checker compares each interval against all 128 physical designs. The preceding community certificate gave 32,757 ppm for a three-cell example. [Gertler et al.](https://arxiv.org/abs/2303.17691) · [Prior certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/195)

## Reproduction

Use Python 3.12 with the official verifier and its adjacent record file. Run these commands from this directory.

```sh
python3 /path/to/official/verifier/check.py submission
python3 -m pip install sympy==1.14.0 python-flint
python3 verify.py --checker /path/to/official/verifier/check.py > reproduced.json
cmp reproduced.json replay.json
```

The first command verifies the standalone central certificate with the verifier's own dependencies. The remaining commands rebuild its exact bytes, compare its midpoint against independent rational field solves, check the entire cover and replay all 2,317 individual certificates. The checker SHA-256 is `ea2a80ac5bd679b31d0fda81a17d1876b936e823b423a2817f9e41139e067859`. [Official verifier package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005024/tests/verifier)

For the optional floating-point exploration, `python3 search.py` prints an integer seed near the central interval and needs NumPy, CVXPY and Clarabel. The stored rational seeds in `cover.json` suffice to reproduce every certificate exactly. [Search log](log.md) · [Cover manifest](cover.json) · [Replay results](replay.json)
