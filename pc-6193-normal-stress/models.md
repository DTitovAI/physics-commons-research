# Two tests of the same criterion

Use (1)–(5) in the [proof](proof.md). The normalization $M$ is that of each model.

## Neutral hadron with electromagnetism off

Take the neutron in a spherical static MIT bag, with spin averaged and equal light-quark masses set to zero. The three valence quarks have the same radial ground state. Use the leading static (heavy baryon) treatment of a rest-frame density, with a constant bag stress and no recoil, gluon exchange, pion cloud, center-of-mass corrections or adjustable external surface traction. The neutron assignment uses isospin symmetry of the strong model. There is no claim here to compute a neutron form factor from full QCD.

We use the microscopic bilinears of [Neubelt et al., Eq. (29) and Sec. V](https://arxiv.org/abs/1911.08906). With $x=kr$, $x_0=kR$ the first positive root of $j_0(x_0)=j_1(x_0)$, $j_l$ spherical Bessel functions, $C=N_c A^2/(4\pi)>0$ in their normalization, and primes here on $x$, those formulas give for $r<R$
$$
 \begin{aligned}
 p &= Ck(j_0 j'_1-j'_0 j_1+2j_0j_1/x)/3-B,\\
 s &= Ck(j_0 j'_1-j'_0 j_1-j_0j_1/x),\\
 P_0&= Ck G(x)-B,\quad G=j_0^2+j_1^2-2j_0j_1/x .
 \end{aligned}
$$
Outside the stress vanishes. In the equilibrium bag $B=CkG(x_0)$, as also follows from distributional conservation across the free boundary. Indeed, the divergence of the step supplies the jump in the normal traction and there is no added surface stress to balance it. The term $-B$ is essential.

The recurrence for $j_l$ gives
$$
 H(x)=j_1^2-j_0j_2=\frac{2}{x^3}\int_0^x u^2 j_1(u)^2\,du>0,\qquad
 G'(x)=-2H(x)/x .
$$
The integral identity follows by differentiating $x^3 H/2$ with $j'_0=-j_1$, $j'_1=j_0-2j_1/x$ and $j_2=3j_1/x-j_0$ and using the limit at zero. Thus
$$
 s=Ck H(x),\qquad P_0(r)=2Ck\int_{kr}^{kR} H(u)\,\frac{du}{u}>0\quad(0\le r<R).   \tag{6}
$$
The integrand is regular since $H(u)\sim 2u^2/45$. This is a sign certificate over the entire interior, without an interpolation from plotted points. By the compact-support case of (3), (2) passes, with strictly positive traction everywhere at every $\tau>0$. In particular $D(0)<0$.

The same certificate works for any sum of occupied spherical Dirac modes of this radial type with positive prefactors $C_i k_i$ (the product of upper and lower component normalization factors is included in $C_i$), a common free boundary and a compensating constant bag pressure. It needs no node restriction or ground-state equation for $x_0$ beyond equilibrium. It gives a quantitative margin for corrections within the same radius. For an extra conserved smooth stress with shear $\delta s$ and zero boundary traction, the sign survives if
$$
       \int_r^R(\delta s(u))_-\,\frac{du}{u}
          \le \sum_i C_i k_i\int_{k_i r}^{k_i R} H(v)\,\frac{dv}{v}
$$
for every $r$, with strict inequality somewhere, where $z_-=\max(-z,0)$. This follows from $P'=-2s/r$. An exterior negative tail needs its own test.

## Hydrogen

Use the leading nonrelativistic two-body Coulomb ground state, point constituents, instantaneous electrostatics, intrinsic Galilean stress at zero average momentum and the field prescription of [Freese, Eqs. (5), (23)–(24), (33)–(34), (41)](https://arxiv.org/abs/2412.09664). Omit fine structure, internal proton structure, radiation and retardation corrections. The separate particle and field stresses have additional isotropic terms. Their sum cancels these terms and has exactly the transverse structure (1). In this convention the published total value is
$$
 D(0)=\frac{M}{\mu}-1
     =1+\frac{m_e}{m_p}+\frac{m_p}{m_e}\ge 3,\quad M=m_e+m_p,\quad
 \mu=\frac{m_e m_p}{M}.
$$
Already the diagonal of (2) fails by at least three, at **every** Gaussian resolution. In particular for each $\tau>0$ there must be an open region of negative normal traction. This uses the total stress. A vanishing or positive radial component of a single constituent cannot decide the sign.

One can locate an entire negative region at sufficiently coarse resolution without assuming a finite slope of $D$ at the origin. Define
$$
 E(\tau)=\pi^{-5/2}\int_{\mathbb R^5}e^{-|k|^2}
             |D(-|k|^2/\tau)-D(0)|\,d^5k.
$$
It tends to zero by continuity and polynomial growth. Rescaling (3) by $q=k/\sqrt\tau$ gives the uniform estimate
$$
 \left|\frac{M}{\pi}(4\pi\tau)^{5/2}P_\tau(2\sqrt\tau\,z)+D(0)e^{-z^2}\right|\le E(\tau).
$$
Consequently $E(\tau)< D(0)e^{-L^2}$ guarantees strictly negative traction through radius $2L\sqrt\tau$. This is a resolution-dependent statement about the chosen tensor. It gives neither a local equation of state nor an instability of the atom.

## What distinguishes the examples

The positive result uses a sign in the microscopic angular shear together with boundary balance. Hydrogen fails even the zero-transfer necessary test due to its total stress. The wavefunction alone cannot supply (2). For the mediator dependence of stress at fixed potential see [Freese on static fields](https://arxiv.org/abs/2609.33151). Changing the underlying tensor changes the input to the criterion.
