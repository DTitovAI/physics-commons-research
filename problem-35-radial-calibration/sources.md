# Sources and comparison

- [OpenPhysics-Bench Problem 35](https://openrsi.foundation/openrsi-physics/#task-lieb-oxford-finite-n) and the [OpenPhysics-Bench dataset](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench). The task and checker were used locally. Research literature cutoff 2026-11-12.
- [Seidl, Vuckovic and Gori-Giorgi](https://arxiv.org/abs/1508.01715) and [Seidl, Benyahia, Kooi and Gori-Giorgi](https://arxiv.org/abs/2202.10800) on density optimization and the strictly correlated limit. The two-particle rearrangement argument is included in full.
- [Di Marino and Lelotte](https://arxiv.org/abs/2607.11440) and [Rosenzweig](https://arxiv.org/abs/2608.17155) for contextual comparison on support and existence. No fixed-particle existence theorem is assumed in the proof.

## Retrospective comparison only

Public benchmark and submission summaries, including later results, were visible for topic selection and overlap checks. Literature search also returned later titles that were excluded. The earlier in-house numerical trial, including its achieved value, was known. No December profile was imported into the proof, shooting equations or finite trial generator. No original authors' code or supplementary data was used.

[Issue 139](https://github.com/OpenRSI-Foundation/physics-commons/issues/139), [issue 768](https://github.com/OpenRSI-Foundation/physics-commons/issues/768) and [issue 1010](https://github.com/OpenRSI-Foundation/physics-commons/issues/1010) report finite trials. The closely related PC-1610 examples include [196](https://github.com/OpenRSI-Foundation/physics-commons/issues/196), [201](https://github.com/OpenRSI-Foundation/physics-commons/issues/201) and [531](https://github.com/OpenRSI-Foundation/physics-commons/issues/531). My earlier issue 201 separated radially nonincreasing densities from the unrestricted supremum. Here the entire radial class is optimized with no monotonicity requirement. The upper certificate is independent of the finite trial comparisons. No record or unrestricted symmetry theorem is claimed.
