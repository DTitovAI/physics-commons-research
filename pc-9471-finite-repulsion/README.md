# PC-9471 · Position-only irreversibility at fixed repulsion in a dilute weakly active Brownian suspension

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009471/) · [Proof](proof.md) · [Internal review](review.md)

A controlled leading prediction in the dilute weak-activity regime. Take the stationary time limit first, then the small-speed coefficient. Its low-density estimate is uniform in particle number. A sufficient joint window is also given. We use smooth even nonnegative finite-range potentials, positive translational diffusivity and fixed positive rotational diffusivity. The claim concerns the requested leading regime. It does not address hard cores or a thermodynamic expansion at arbitrary fixed speed.

For labelled positions alone and $d\ge2$, the stationary KL rate satisfies $\lim_{v\to0}\sigma_{N,L}(v)/(Nv^4)=(N-1)\mathcal C_\gamma/V+O(\rho^{3/2})$, $\rho=N/V$. The error constant is independent of system size at low density. Equation (1) gives $\mathcal C_\gamma$ from the equilibrium diffusion of one interacting pair at masses $\gamma=(d-1)D_r$ and $2\gamma$ and a weighted gradient projection. It is positive for every nonzero potential in the stated class. For central forces the extra perpendicular field vanishes. The weak-potential limit recovers the earlier Fourier formula.

A reversal of the passive stationary past turns the corrector variance into a positive expression with a transposed Jacobian. A periodic gradient and a complementary divergence-free field with external Gibbs factors removed control the many-body projection. Conditional contact counts bound its error. Restarted orientation filters and finite-history interpolation justify the time limit and give an explicit size-dependent speed remainder.

Qingyun Qian and Huai-Ming Yu [#4211](https://github.com/OpenRSI-Foundation/physics-commons/issues/4211) obtained the position score and finite-box corrector and a positive pair spectrum after an additional weak-force limit. Their [#5205](https://github.com/OpenRSI-Foundation/physics-commons/issues/5205) uses the weak-force spectrum in an inverse problem. The density and speed powers in the weak-force limit are already known. Here the full fixed interaction stays in the pair dynamics and measure, and the density error is bounded for the many-particle speed coefficient.

[Dabelow and Eichhorn](https://arxiv.org/abs/2308.03625) · [Korbel et al.](https://arxiv.org/abs/2604.26601) · [Knight, Kaveh and Pruessner](https://doi.org/10.1103/xbk2-ggcf) · [Knight and Pruessner](https://arxiv.org/abs/2605.29201) · [Cao et al.](https://arxiv.org/abs/1907.11459) · [Dabelow et al.](https://arxiv.org/abs/1806.04956) · [Dabelow and Eichhorn on hidden noise](https://arxiv.org/abs/2011.02976)

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks 198 exact mode normalizations and 625 external-weight derivative cases. A radial solver is compared with Fourier quadrature at weak force and tested at three persistence rates for a finite repulsion on three grids.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
