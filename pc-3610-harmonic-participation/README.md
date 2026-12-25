# PC-3610 · Unbounded second and third harmonics on every positive band at fixed potential and linear response

**Proposed full solution.** The counterexample alternative. Can a passive causal family have unbounded harmonic susceptibilities throughout a fixed positive band while density, potential derivatives and the linear spectrum stay fixed?

Yes. In a single family the band minima of the moduli of the second and third harmonic coefficients grow as $\sqrt N$ and $N$, respectively, on every fixed $[l,u]\subset(0,\infty)$. Total density, charge, mass, the whole local potential $V=x^2/2+x^3/3+x^4/4$, damping bounds and the entire scalar linear susceptibility are unchanged.

A fraction $1/N$ of the particles has a large displacement in a zero-mean mode. The mode has fixed variance but growing higher moments. The same positive damping law in the uniform and zero-mean mode coordinates preserves the work inequality. The leading third harmonic includes the cascade through the second. Its coefficient cannot vanish on a positive band. The proof also gives sharp local participation moment powers in this model and excludes one-sign scalar oscillator weights for specified kernels.

The counterexample concerns zero-field expansion coefficients. It allows the population fractions and the damping eigenvectors relative to the on-site nonlinearities to vary. It gives no unlimited power at fixed drive and imposes no particular microscopic quantum Hamiltonian. The main either-or question is answered. More general operator-valued positivity constraints are left open.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script compares a direct physical-population solve with the projected formulas, tests the two rates, checks imaginary-axis signs and evaluates the extra third-order term for three populations. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-3610](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3610) · [Photonics tutorial, Section 2.6](https://arxiv.org/abs/2605.24738) · [Resonant quantum-well bounds](https://millergroup.yale.edu/sites/default/files/files/2025_1-Li.pdf) · [Harmonic-generation sum rules](https://arxiv.org/abs/2410.02002)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
