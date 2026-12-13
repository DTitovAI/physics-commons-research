# From expected profiles to a law of large numbers for two pinned chains

[PC-2944](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2944) · Denis Titov · Independent researcher · AI-assisted research

**Proposed full written answer to both remaining targets.** At each fixed diffusive time the tested empirical energy converges in probability to the heat equation. The two systems are the scalar chain with Brownian rotations on adjacent momenta and the planar chain with a rapidly updated chaotic magnetic force. The second result uses the regular independent phases of the source model and $\epsilon_N\le N^{-\alpha}$ with $\alpha>6$. On the normalized energy shell the variance vanishes. A separate example deals with the ambiguity of allowing arbitrarily sharp size-dependent initial phase densities.

## Reading order

1. [Theorem and fourth-tensor proof](proof.md). Estimate (14) rules out persistent momentum concentration on a diffusive interval. The law of large numbers follows using (16) and the deterministic comparison.
2. [Scope and counterexamples](scope.md). Smoothness for each size alone would allow an almost frozen deterministic drive. Random total energies also distinguish convergence in probability from an unconditional variance claim.
3. [Energy coordinates and modes](modes.md). This gives the two diffusion coefficients and the test used to estimate fluctuations.
4. [Phase transfer](transfer.md). Equation (10) controls the deterministic comparison, with the dimensional cost of the observable accounted for in Section 3 of the main proof.

The last two appendices and the mode check are shared with PC-2943, which concerns expectations at fixed period. The fixed-period mean theorem is not used here.

## Scientific context

- [Canestrari, Liverani and Olla, Heat equation from a deterministic dynamics](https://doi.org/10.1007/s00222-026-01429-1), [arXiv version](https://arxiv.org/abs/2310.13338). Definition 2.2 specifies the phase law, Theorem 2.7 the mean limit, and Section 2.1 the fluctuation question. Appendix A gives the single-map estimate used here.
- [Komorowski, Olla and Simon](https://arxiv.org/abs/2609.11229), introduction and Theorem 2.7, prove a law of large numbers for Poisson velocity flips with additional Fourier fourth-moment control. Rotating adjacent momenta and rotating planar velocities with a deterministic drive are the two separate targets here.
- [Kang and Schenker, Sections 3.1–3.2](https://arxiv.org/pdf/0808.2784) provide related background on averaged propagation with a Markov potential and translation of environmental variables. The fluctuation argument here uses continuous rotations and the mechanical commutators in (13).

## Reproduction and scope

From this directory run the following with Python 3, NumPy for the first script, and optionally Lean 4.35.0 with the Mathlib revision in [the report](lean-report.json).

~~~
python3 -IB modes_check.py
python3 -IB rotations.py
lake env lean Rotations.lean
~~~

[Mode tests](modes_check.py) with [output](modes-output.txt) compare the full and relative-coordinate generators and test the curvature for both noises. [Rational calculations](rotations.py) with [output](rotations-output.txt) check the recovery of bond rotations, its lifting to four slots and the rotation average. [Six Lean lemmas](Rotations.lean) check the nested commutator simplification, a bracket inequality, the angle identity and inequality, the delocalization rearrangement and the scaling of the variance terms.

These are supplementary checks. The hydrodynamic limit and transfer estimates require mathematical review. No official verdict or complete formal proof is claimed. The [work log](log.md) and [technical trace](trace.jsonl) document the work.
