# PC-9752 · Strictly jammed periodic sphere packings of arbitrarily low density in every dimension at least four

**Proposed full solution.** For each fixed $d\ge4$ the packing fraction has infimum zero with positive, possibly unequal radii. Strict jamming is tested in the specified periodic cell, including all volume-nonincreasing cell changes.

For each large integer $N$, a curved planar network with three families of thin strips is lifted by columns in $d-2$ normal dimensions. Additional balls over one orientation of triangles touch the nearest normal simplex at each of three columns. These contacts eliminate relative slides and mixed cell shear. The construction has $O(N)$ ball orbits in cell volume of order $N^2$, with radii bounded above and away from zero at fixed dimension. The proof includes two verifications of the planar rigidity step.

This addresses the higher-dimensional density question motivated by Dennis and Corwin. The claim allows differing radii and concerns the given cell. It does not include a uniform elastic modulus, strict jamming on every finite cover, or equal radii.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script includes exact sign and contact checks, normal simplex tests, numerical planar constructions and tests of the auxiliary tangencies. The finite tests illustrate the analytical proof. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9752](https://openrsi.foundation/openrsi-physics/commons/p/PC-009752/) · [Dennis and Corwin, discussion before the conclusion and Supplement I–III](https://arxiv.org/abs/2006.11415) · [#733](https://github.com/OpenRSI-Foundation/physics-commons/issues/733) · [#1492](https://github.com/OpenRSI-Foundation/physics-commons/issues/1492) · [#3809](https://github.com/OpenRSI-Foundation/physics-commons/issues/3809)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
