# PC-747 · Global evolution under a focusing condition

**Partial written result for [the public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-747).** We treat the planar spatially local, unnormalized equation. The hypothesis is a smallness test on the initial joint positions and headings. It holds for small spatial density with no restriction on the distribution of the headings. It also allows examples with arbitrarily large total mass and arbitrarily large density peaks simultaneously. The question for arbitrary smooth nonnegative spatially compact data remains open in this work.

1. [Theorem and proof](proof.md). Existence, smooth continuation, quantitative short-time and long-time bounds, a necessary condition for breakdown and examples.
2. [Sharp short-time estimates](sharpness.md). Reverse paths in the actual nonlinear field show that both uniform powers are attained in scale. A bounded-density variant gives the initial data for the next experiment.
3. [Prediction with finitely many measured moments](memory.md). Two preparations match all initial time derivatives of spatial density up to any prescribed finite order. At a time tending to zero one develops a large peak at the origin and the other does not. A joint position and heading statistic separates this pair.
4. [Diffusion](diffusion.md). Absolute error estimate for the flux at a fixed observation radius and a macroscopic convergence argument. The constitutive formula is credited to Degond, Frouvelle and Liu.
5. [Literature and scope](sources.md) and [development summary](log.md).

## Reproduction

From this directory, with standard Python 3 and assertions enabled, run

    python3 -IB check.py
    python3 -IB jets.py
    python3 -IB replay.py

Compare the first output with [checks.txt](checks.txt), allowing for last-place floating-point differences. The angular tests include a deliberately incorrect closure. The finite-mode comparison is a diagnostic for the predicted diffusion coefficient, not a simulation of the singularity question. The second command checks the nonlinear moment recursion in exact fractions for seven local test pairs, including a lower-mode control for each pair. Compare with [jets.txt](jets.txt). These are tests of which derivative first distinguishes the inputs, separate from the estimates at positive time. The last command reconstructs the research files in memory from the selected [technical record](actions.jsonl).

[Flux.lean](Flux.lean) contains eight auxiliary facts. [lean-report.json](lean-report.json) gives the Lean and Mathlib versions, command and file digest. The PDE proof is written and requires independent review. These local checks do not test the official Lean target.
