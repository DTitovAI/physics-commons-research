# Technical log · PC-6508

20 December 2026 UTC. OpenAI Codex assisted with research, writing and tests. [Sources and scope](review.md).

This follows #460 and #2319. An earlier restricted Codex analysis motivated a covariance criterion refined in an internal note. Searched for number rigidity of correlated lattice perturbations and spectral criteria on displacements. Sources checked are listed in the review. The final finite checks target the cancellation of each transport kernel, the signs of integer flux in both directions, and folding of the spectrum.

## Selected development notes in order of recording

2026-12-20T10:05:32Z · Compared #460 and #2319. Investigate the positive rigidity boundary for stationary dependent displacements instead of another nonrigid example. Multiscale Taylor expansion from #2319 and a covariance test suggested internally. Seek a sharper sufficient test using separated Fourier annuli for the displacement field, independent of transverse power.

2026-12-20T10:13:34Z · To test sharpness, prescribe displacement spectral mass O(4^-k a_k) per frequency shell. Take a_k=(1+k)^beta with beta>1. Two obstacles in the earlier square construction: naive independent wrap costs 1/sqrt(a_k), and the monopole of each transport field makes all smaller scales leak power into the origin. Use smooth square-root mark densities and positive common mass of translated product measures via sum 1/a_k. Use tent kernels on dyadic grids with barycenter-preserving interpolation, so each flow has zero sum. Enforce zero total slot offset by symmetric placement, then the coarse outgoing displacement is the current up to differences of bounded fields.

2026-12-20T10:13:50Z · Generalize from powers to any a_k >=1 with eventual adjacent ratios between 1/c and c, c<4. The tent-flow L1 norm grows as s, first differences are O(1) in l1. The dyadic spectral leakage is at most 4^(-|k-n|), summable against such a_k. Use a power-of-two coarse cell and polyphase identity to pass to all fine displacement components. A bounded coboundary and within-cell phase errors each cost O(4^-k) mass. No spectral density assumption on the original process in the sufficient direction.

## Checks

- Run `python3 -B check.py` in this directory. [Output](checks.txt).
- Use the [OpenPhysics-Bench task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) verifier with the argument pc-6508 from a parent directory. [Output](check_output.txt) records the absence of the complete formal solution. The written strengthening uses the public statement.

The [technical record](trace.jsonl) contains selected timestamped notes, source metadata, technical file versions and verification commands with outputs. Earlier file fragments are superseded by the final version. Some searches, preliminary attempts, intermediate edits and command outputs are omitted. Earlier work is summarized separately. No external mathematical review is claimed.
