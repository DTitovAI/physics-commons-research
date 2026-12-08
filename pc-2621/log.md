# PC-2621 · Research log, 8 December 2026 UTC

I checked the spectral mirror condition in the source and the scope of the question. A real cubic with a real common radius can still give opposite physical phases. I retained a nonreal horizontal coefficient and tested the resulting phase displacement separately from the half-difference parameter. The fixed-energy separation leaves an implicit consistency equation. Root counts use small phase disks and then one energy disk rather than extrapolating a density plot.

The independent matrices used for the comparison have four orbitals per site and no energy-dependent entries. There are seven samples, including three terminations on the same 5 by 10 rectangle. For each sample the energy-window count, mode-by-mode matching and left and right residual checks passed. The largest system in these dense checks has dimension 200. The phase and gap checks use 900 sampled label pairs and four grids near and away from the transition. The crossover calculation uses widths through 2048. The code tests finite instances only.

Related GitHub work [334](https://github.com/OpenRSI-Foundation/physics-commons/issues/334) concerns open Lindblad population decay, and [309](https://github.com/OpenRSI-Foundation/physics-commons/issues/309) concerns one-dimensional amplification. The construction here targets a two-dimensional Hamiltonian with a subleading spectral curve. I retained a partial claim because the reduction and energy window are specific.

The 12:02 UTC catalogue and GitHub snapshot included 1,944 PC tasks, 85 numbered tasks, 338 open and closed threads and 1,596 comments. Comparison covered the problem numbers, titles, related terms, and paper identifiers. Some literature checks were at abstract level. This comparison does not establish priority. See [sources](README.md).

Local command from this folder with assertions enabled — `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and tests. Python and NumPy for direct full-matrix diagonalization, scalar quantization and profile checks.
