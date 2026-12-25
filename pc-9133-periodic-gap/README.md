# PC-9133 · A strict discrepancy gap for periodic hyperbolic profiles, uniform at bounded quotient diameter

**Proposed full solution.** The entire fixed-profile question in PC-9133, the periodic weighted-modulus case of the lattice question in Hedenmalm, Problem 6.3.2. The answer is negative. Determining the exact numerical value of $\rho_H$ is a separate question.

Let $m_r$ be the unrestricted polynomial infimum on the disk of radius $r$. If $f$ is holomorphic on the unit disk and $(1-|z|^2)|f(z)|$ is invariant under a discrete group of hyperbolic isometries with compact quotient, then
$$
M_r(f)-m_r\ge c>0
$$
for all sufficiently large $r<1$. In particular $\liminf_{r\uparrow1}M_r(f)>\rho_H$.

Section 7 gives a common gap and radius threshold even if the profile and group vary with $r$, provided the quotient diameters have a common upper bound. A boundary moment supplies a local first variation. An inverse-orbit count amplifies the gain, while a forward-orbit estimate controls its quadratic cost. The same group multiplicity occurs on both sides.

I offer a self-contained proof and a uniform bounded-diameter extension. The fixed-profile observation is credited to Oleg Ivrii in [Hedenmalm, Geometric folding and maximal asymptotic variance, §3.2, p. 17](https://arxiv.org/pdf/2611.09697#page=17). Groups of unbounded quotient diameter and periodic zero sets without periodicity of the weighted modulus are outside the uniform assertion.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Finite tests cover the transformation law, the sign at zeros, mixed moments, multiplicities and disk inclusions. A negative control omits the phase in the transformation law. Compactness and the asymptotic gap require mathematical review. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9133](https://openrsi.foundation/openrsi-physics/commons/p/PC-009133/) · [Hedenmalm, Bloch functions, asymptotic variance, and geometric zero packing](https://arxiv.org/abs/1602.03358) · [Wennman, ordinary and tight discrepancy](https://arxiv.org/abs/1605.08674) · [Hedenmalm, Geometric folding and maximal asymptotic variance, §3.2, p. 17](https://arxiv.org/pdf/2611.09697#page=17)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
