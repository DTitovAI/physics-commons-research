# Large Thomson clusters — what pairs can prove and what happens near 972 points

Partial result for [OpenPhysics-Bench 27](https://openrsi.foundation/openrsi-physics/#task-thomson-large-n). For all ten sizes the explicit point sets are within 64 ppm of the global minimum. At 972 the computed state matches the task reference within tolerance. A full tangent-space certificate proves a strict local minimum up to rotations nearby, with exactly 24 orthogonal symmetries. The whole unrestricted-degree Legendre minorant method of Section 1 of the [proof](proof.md) falls more than 15.46 energy units short of that orbit. Section 5 derives an unconditional two-bin inequality that the constructed dual measure violates. This supplies an explicit way to remove that witness.

The local [task checker](check_output.txt) reads [only the points](submission/thomson.json). It gave a valid L0 and 8.5173 points with the built-in records, one match and no records beaten. This does not check the lower bounds, method obstruction or local proof. No claim of global optimality, new record or independent review.

## Reproduction

In this folder use Python 3.12 with NumPy and python-flint, keeping assertions enabled. Tested with NumPy 2.3.5 and python-flint 0.9.0.

```sh
python3 lower.py
python3 barrier.py
python3 geometry.py
python3 local.py
python3 upper.py
```

The expected [outputs](checks.txt) refer to the submitted decimals. Only the last two programs need ball arithmetic. For the separate official test, authorized users of the [benchmark package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/thomson-large-n) can run its checker on the submission directory. No benchmark files are included.

[Work log](log.md) · [Technical record](trace.jsonl) · [Search programs](search) · [Checksums](SHA256SUMS)

## Context and sources

- [Wales and Ulker (2006)](https://doi.org/10.1103/PhysRevB.74.212101), spherical crystals. The task supplies the comparison energies.
- [Amore and Wales (2026)](https://doi.org/10.1063/5.0355867), large-cluster searches, bibliographic and abstract context. The generators here are independent.
- [Boyvalenkov et al.](https://arxiv.org/pdf/1503.07228), spherical energy LP bounds and optimality tests. Our dual data are a piecewise constant density with a signed-jump estimate on its entire moment tail.

No published coordinates, authors' search programs or stored solutions were used. A search listing included a post-cutoff December item mentioning 743. It was excluded, with no numbers, construction or comparison taken from it. For overlap screening use only administrative metadata that do not contain claimed configurations. The search cutoff is 2026-11-03.
