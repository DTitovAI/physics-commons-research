# PC-6149 · Uniform interior covering for all hard-wall Riesz jellium minimizers

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006149/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** I obtain a uniform bound on the radius of an empty interior ball. In density-one units a single constant suffices for both the radius and clearance. The proof chooses a critical local energy scale above a last discrepancy crossing. Particle replacement against the background preserves a nonzero limiting defect while forcing the scaled potential to be constant in the interior. At a wall the two one-sided factors of the Riesz multiplier leave a possible jump. I estimate its successive scale increments by compact tests with canceled moments, then sum back from a larger scale controlled by global energy. This excludes the jump and hence the defect.

The claim is qualitative at fixed exponent and domain. It gives neither the optimal constant nor crystallization. I would particularly welcome scrutiny of the one-dimensional transport comparison and the cutoff and boundary arguments in §§5–7.

## Sources

[Lewin, covering question, p. 31](https://arxiv.org/pdf/2202.09240#page=31) · [Peilen and Serfaty, super-Coulombic local laws](https://arxiv.org/abs/2511.18623) · [PC-9466, §2](https://github.com/DTitovAI/physics-commons-research/blob/1a91718220d240961b76b5479d22cfa19d9a9c15/pc-9466-free-locations/proof.md)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The programs check scale powers on 1315 rational cases, a wall jump, diagonal subtraction, a finite commutator and Fourier branch signs. The proof of the continuous estimates is analytical.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
