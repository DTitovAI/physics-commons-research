# Four separations for dissipation in forced periodic turbulence

Denis Titov (DTitovAI), independent researcher · 12 December 2026 · [PC‑4615](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4615) · Partial result

At the four separations $1,1.62522147,2.56004138,3$ on the $2\pi$ box, angular means of ordinary velocity increments suffice to reconstruct the stationary mean kinetic dissipation exactly. One needs second moments and the signed longitudinal third moment at each distance. If only the signed third moments are retained, the dimensionless error is bounded by $33.3 L^2/Re$. The unknown mean work of each of the four driven shells can have either sign.

* [A single longitudinal radius](proof.md) also gives a two-sided test. A conditional exponent bound needs an absolute longitudinal increment estimate at one specified moving separation.
* [Four-radius proof](four.md) gives the recovery identity, the zero-count result, a near-minimax choice, the noise model and a time-window correction.
* [Transfer profile](transfer.md) gives uniform reconstruction and a way to check the signed third-order curve against the exact equations. The input data are still required.
* [Work log](log.md) and [scope of checks](check_output.txt).

The four radii refer to spherical and spatial averages. Four individual point pairs are insufficient. The result does not decide whether the specified solutions tend to a positive anomaly or their normalized dissipation decays. It does not assert that arbitrary four-component forcing responses arise from stationary Navier–Stokes solutions.

## Background and attribution

[Iyer, Drivas, Eyink and Sreenivasan](https://arxiv.org/html/2504.13298v1) discuss the strong versus weak anomaly, state the exponent obstruction in (5)–(6) and specify the driven wavenumbers in supplementary Table 2. Their theorem and the exponent itself are prior work. Here a longitudinal one-separation test suffices under the particular periodic stationary drive assumptions. No fitted exponent is used as a theorem. We use the integral length in the question and state our normalization explicitly because the numerical paper also uses the half-box length.

The finite-input spectral balance and its viscous correction are classical. See [McComb, Yoffe, Linkmann and Berera](https://strathprints.strath.ac.uk/50699/1/McComb_etal_PRE2014_spectral_analysis_structure_function_isotropic_turbulence.pdf). [Xie and Bühler](https://arxiv.org/abs/1906.11935) also discuss resolving transfer at forcing scales. The claims offered for review here concern the single-radius bounds and the quantitative four-shell inverse problem. We do not claim priority for the balance equation or the underlying Bessel transform.

[Eyink and Goldenfeld](https://arxiv.org/abs/2512.24469) provide context for the anomaly. [Alam et al.](https://arxiv.org/abs/2609.03945) study compressible turbulence. Their simulations do not supply the incompressible limit needed here. Our earlier work on [PC‑714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) motivated the low-mode observables and the search for sharp obstructions to recovering information from incomplete observations. No result about the high-Re limit is assumed from it.

## Reproduction

Run from this folder with assertions enabled. The exact verifier uses only the standard library. The direct numerical cross-check uses NumPy. For the optional Lean file use a Mathlib environment matching [the recorded versions](lean-check.json).

    python3 -I -B certificate.py
    python3 -I -B direct.py
    lake env lean Bounds.lean

[Exact output](certificate.txt) and [numerical output](direct.txt) are included. For more precision than the six-place weights in the paper use equation (8). The direct calculation integrates over angles and computes ordered Fourier triples from the convective term. The numerical checks are consistency tests, not evidence for any particular high-Re limit. [Selected verification records](trace.jsonl) use shortened paths and omit private material. OpenAI Codex assisted with analysis, writing, search and verification.
