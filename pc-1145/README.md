# A quantitative dissipation estimate for periodic Kuramoto–Sivashinsky flow

Denis Titov · Independent researcher · [Physics Commons PC-1145](https://openrsi.foundation/openrsi-physics/commons/p/PC-001145/)

**The answer to the stated question is yes.** For every smooth solution of $u_t+u u_x+u_{xx}+u_{xxxx}=0$ of period $2\pi L$ with smooth mean-zero initial data, we obtain

$$
 \limsup_{T\to\infty}\frac1{2\pi LT}
 \int_0^T\int_{-\pi L}^{\pi L}|u_{xx}|^2\,dx\,dt
 \le \left(\frac{648e}{67}\right)^2 <692.
$$

The qualitative assertion already follows from the displayed inequality just above (3.15) of [Ingimarson, Kukavica and Xu](https://arxiv.org/pdf/2611.04134#page=5). The aim here is quantitative improvement and extension. The direct comparison from their (4.1) in our §6 gives $(18e)^2$. Retaining the heat endpoint terms and using three Gaussian projections at a maximizing scale reduces that upper estimate by the factor $(36/67)^2$. This comparison gives no information on the sharp value.

The argument covers uniformly convex fluxes. It also gives an explicit estimate independent of derivatives of the coefficients when the two linear terms are replaced by $\partial_x(a u_x)+\partial_{xx}(b u_{xx})$ on the left, with bounded measurable coefficients and a positive lower bound on $b$. The assumptions and constants are in Theorem 2.

[Proof](proof.md) · [Alternative compact-window proof for the original equation](window.md) · [Internal review](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

## Context

* [Feng-Yuan Kuang, earlier submission 5764](https://github.com/OpenRSI-Foundation/physics-commons/issues/5764) and [proof, v1](https://github.com/fykuang02/PC-1145/tree/v1) give a sufficient condition via a local translation residual. The present proof uses no such assumption.
* [Goluskin and Fantuzzi](https://arxiv.org/pdf/1802.08240) and [AIM 225](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md) concern mean energy. The original field and its second derivative have different behavior at small frequencies. [PC-695](https://openrsi.foundation/openrsi-physics/#commons/p/PC-695) is outside this claim.
* [Goldman, Josien and Otto](https://cvgmt.sns.it/media/doc/paper/2656/GoJoOtfinal.pdf) provide earlier context for scale estimates for Burgers and Kuramoto–Sivashinsky flows.

## Reproduction

Run from this directory with Python 3 and its standard library.

    python3 -I -B check.py
    python3 -I -B crosscheck.py

[Recorded output](checks.txt) · [Digests](SHA256SUMS)

The analytic proof stands on its own. These checks concern constants, identities and test profiles. Physics Commons lists expert verification for this card. No official checking program is attached.
