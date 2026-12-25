# PC-3608 · Exact absorption versus permittivity flatness trade-off and the unique optimal loss profile

**Proposed full solution.** For every intermediate absorption cap, what is the least uniform real-part error below the vacuum value, and which spectrum achieves it?

Write $a=\omega_1^2$, $b=\omega_2^2$, $X=(a+b)/(b-a)$ and $D=\varepsilon_0-\varepsilon_m$. For $0<k<1$ put

$$
 e=\int_0^k\sqrt{\frac{k^2-t^2}{1-t^2}}\,dt,\qquad
 h=\int_k^1\sqrt{\frac{t^2-k^2}{1-t^2}}\,dt,\qquad
 C=\frac{D}{e+\int_1^X\sqrt{(t^2-k^2)/(t^2-1)}\,dt}.
$$

There is exactly one $k$ with $Ch=A$, and $E(A)=Ce$. In the integral for $h$, replace the lower limit by $\max(k,|X-2ab/((b-a)\omega^2)|)$ and multiply by $C$ to get the optimal absorption. It reaches the cap in the middle and vanishes at both band edges.

For the lower bound I extend harmonic measure by one across a rectangle, compose with the passive response and compare inward derivatives on the negative squared-frequency ray. A conformal map after a real Möbius transformation attains equality. For $D=1$, band $[1,2]$ and $A=3/8$, the formula gives about $0.212182$ versus $0.300000$ from mixing the endpoints.

The passive spectral class allows an atom at zero. Uniqueness holds in that class. Positive-frequency damped oscillators also approach the infimum while respecting the cap. No bound on the external spectral weight is imposed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks the endpoint limits and monotonicity on grids, recovers the exterior response from the proposed spectrum and tests the on-band real part by logarithmic layer integration. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-3608](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3608) · [Photonics tutorial, OQ 1](https://arxiv.org/abs/2605.24738) · [Flat-real-part extremum](https://arxiv.org/abs/math/0506620) · [Refractive-index bounds](https://arxiv.org/abs/physics/0507001) · [Passivity](https://arxiv.org/abs/1405.0238) · [Stieltjes representation](https://arxiv.org/abs/1610.08592)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
