# Research log · PC-91519

[Proposal #15277](https://github.com/OpenRSI-Foundation/physics-commons/issues/15277) · [Yamanouchi and Shiraishi](https://arxiv.org/abs/2611.08974) · [Lipka-Bartosik et al.](https://arxiv.org/abs/2303.05524) · [Mitsuhashi and Tajima on nonstationary targets](https://arxiv.org/abs/2612.30382) · [Yamanouchi, Ishii and Shiraishi](https://arxiv.org/abs/2612.30030) · [Mitsuhashi and Tajima on first order](https://arxiv.org/abs/2612.30361)

The proposal cites the first-order rate and the second-order converse. The matching thermal construction in the dichotomy paper assumes a stationary target. Here both states have coherence. I found no previous solution submission to this question in the records searched.

Start with the fixed-error inverse. A fidelity computation alone would lose the trace-distance objective. Compress to one vector per energy. Positivity, time covariance and Gibbs preservation leave an optimization with one energy ceiling. The positive eigenvalue is simple whenever the optimum error is positive.

For the reverse bound, separate waste labels across shifts and bath microstates. Keeping the same label across the input energies of a given shift preserves coherence. The extra failure labels fit at positive output energy. Count all columns simultaneously before extending the isometry.

Step witnesses and random rounding of shifts give both directions of the discretization identity. A nondecreasing error curve alone could have plateaux. Truncation shows the target cannot optimize, then Hermite contraction under a rotation gives strict increase. A tail witness strengthened the bound to strict separation from the quoted converse.

The local checks cover inverse signs, waste counts in 15 energy shells, preservation of off-diagonal terms, trace distance, 360 fractional-shift comparisons and three Gaussian rotations. The worked example gives an error-gap term of about 0.00006026. These are diagnostics for an analytic proof. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T20:53:13Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
