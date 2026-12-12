# Sharpness of the transverse speed scale, and the common-data barrier

Companion to [the constructive result](delayed.md) and [the rigidity theorem](transverse.md) · PC‑3128

## The smallest uniform scale in the transverse bound

Use the longitudinal lift, or choose $H=\tfrac14\sin(2\pi\cdot)$ and remove the known force shift in the torus observation. Work at Schmidt number one. Among triangular flows with bounded energy, a solenoidal transverse velocity equal to a uniformly Lipschitz flow plus a remainder bounded by $C\sqrt\nu$ excludes a common non-Dirac limit under the observation conditions of [the rigidity theorem](transverse.md). The example below also fits its nonwrapping regime after removing the force shift. Indeed by the maximum principle the oscillator contributes a displacement in $[-1/4,1/4]$ over any of our lags. The force correction differs from its deterministic translate by a uniformly vanishing amount in probability. This is sufficient in the lifting argument.

**No factor tending to infinity, however slowly, can replace the constant in this uniform sufficient condition.** For every prescribed $K(\nu)\to+\infty$, we can require
$$
 \sup_{0\le r\le1}\|b_j(r)\|_\infty\le K(\nu_j)\sqrt{\nu_j}
$$
while retaining the non-Dirac limit and positive dissipation. This is an existence result along a common sequence. It does not say that all remainders larger than the stated scale produce dispersion.

Keep $L=j^{32}$ and the other cell parameters of [the construction](delayed.md). Choose the integer $N_j\ge e^L$ large enough that at $\nu_j=1/(N_j^2L)$ one has $K(\nu_j)\ge e^{L/4}$, with $\nu_j$ decreasing to zero. Replace only the amplitude and frequencies by
$$
 \epsilon_j=\sqrt{\nu_j}\, e^{L/4},\qquad
 k_m=\left\lceil \epsilon_j^{-1}\exp(Ld_m^2/(4\tau))\right\rceil.
$$
Then $\epsilon_j\to0$, $\epsilon_j^2 L\to0$, $k_m\sqrt{\nu_j}\le e^{-L/8}+\sqrt{\nu_j}$ and $k_m\epsilon_j$ lies between $e^{Ld_m^2/(4\tau)}$ and twice that number. These are precisely the bounds used on $\epsilon_j,k_m$ in §§3–7. The map $z\mapsto N_j z$ still preserves normalized measure, and $N_j\sqrt{\nu_j}=1/\sqrt L$. All conclusions follow. For this version one may even impose any fixed $0<\alpha<1$ and a vanishing transverse $C^\alpha$ norm, by further increasing $N_j$ so $\epsilon_j(N_j L)^\alpha\to0$. The **longitudinal** $C^\alpha$ norm remains uncontrolled.

## Why a common smooth start is a major change

For any smooth Euler solution $v$ on $[0,T]$ with the same smooth force as the classical Navier–Stokes sequence $u^\nu$, suppose $u^\nu(0)\to v(0)$ strongly in $L^2$. The periodic difference energy inequality gives
$$
 \frac d{dt}\|u^\nu-v\|_2^2
 \le 2\|\nabla v\|_\infty\|u^\nu-v\|_2^2+\nu\|\nabla v\|_2^2.
$$
Indeed retain the negative viscous gradient square and use Young on its pairing with $\nabla v$. Thus the difference tends to zero in $L^\infty_t L^2_x$. Compare a lifted backward stochastic trajectory $X^\nu_r$ with the Euler characteristic $X^v_r$ starting from the very same terminal point. Split the velocity difference at the stochastic position, and use Gronwall, Brownian maximal bounds and preservation of uniform volume by the stochastic transition. With fixed $Sc>0$ one obtains
$$
 \int_{\mathbb T^3}\mathbb E\sup_{0\le r\le T}
 |X^\nu_r-X^v_r|^2\,dx
 \le C_{v,T,Sc}\left(\nu+\int_0^T\|u^\nu-v\|_2^2\,dr\right)\longrightarrow0 .
$$
Consequently at any fixed earlier time a common conditional weak limit on a positive-volume set must be a point mass almost everywhere there. This is a conditional obstruction. A positive construction with the same smooth initial datum in the registered setting would, in particular, rule out a smooth Euler solution up through that terminal time for those data. This calculation proves no Euler singularity. In our construction the failure of strong compactness of the initial longitudinal velocity is explicit.
