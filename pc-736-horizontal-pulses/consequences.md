# Consequences for the small-component question

These are statements for the genuine unforced whole-space equation. They use the [range theorem](range.md). The velocity data constructed there are smooth compactly supported, so $\dot H^{1/2}$ membership and both curl hypotheses in [PC‑736](https://openrsi.foundation/openrsi-physics/#commons/p/PC-736) hold. The specified initial component has **zero inhomogeneous norm**. No reduction of the stated initial condition to a time-dependent or homogeneous one is necessary.

### 1. Robust breakdown would refute the proposed criterion

Fix $s>5/2$. If there is a nonempty open set in $H^s_\sigma(\mathbb R^3)$ on which every maximal strong solution breaks down in finite time, (7) produces a solution starting with zero vertical velocity whose time-$T$ state belongs to that set. Its strong continuation is unique. A global Fujita–Kato continuation from its initial datum would continue the smooth solution from this positive time, impossible by persistence of regularity in the strong class. Hence the existence of such an open set implies a negative answer to PC‑736.

Conversely, an affirmative answer to PC‑736 would imply that global data are dense in $H^s_\sigma$, even in each nonempty fiber of any fixed finite list of continuous linear observations. Indeed take the initial data given by (7) with those observations, apply the hypothetical criterion to the horizontal data and restart at $T$. This conclusion does not say global data are closed. A hypothetical single blowup datum need not be an interior point of blowup data. Nor does arbitrary accuracy at a fixed time give continuation estimates on approximating solutions.

The argument also shows that any trajectory smooth on a prescribed compact interval can be approximated there, after a short initial time shift, by trajectories starting horizontal. Apply (7) to its starting state and then finite-time continuous dependence. One obtains the same claim even when $T$ is prescribed sufficiently small, with the approximating input chosen accordingly.

### 2. Global examples with large effects in every direction

Use the classical global regularity of smooth finite-energy axisymmetric data without swirl (e.g. the background discussion in [Gallay and Šverák](https://arxiv.org/abs/1510.01036)). There are nonzero compactly supported smooth examples $v$ with no identically zero directional component. For instance take $v=\mathrm{curl}\,\mathrm{curl}(\chi e_3)$ with a smooth compact radial bump $\chi$ such that the horizontal and vertical derivatives in this formula are nontrivial. The horizontal vector is radial in the horizontal plane, with both orientations obtained by rotations. The third component is $-\Delta_h\chi$. Varying the azimuth first and then looking at the vertical component proves the assertion.

For $s>5/2$ any global smooth $H^s$ datum of finite energy has a neighborhood of global data. Here is the needed argument. The energy identity gives bounded $L^2$ and a sequence of times with gradient $L^2$ tending to zero. By interpolation the homogeneous half-derivative norm then becomes arbitrarily small. Use finite-time $H^s$ stability to reach such a time with the same strict smallness for all nearby data, and the standard Fujita–Kato small-data result from then on. Alternatively the smallness step follows from
$$
 |(u\cdot\nabla u,|D|u)|\le C\|u\|_{\dot H^{1/2}}\|u\|_{\dot H^{3/2}}^2
$$
by the three $L^3$ factors and the homogeneous Sobolev embedding; absorption gives the critical energy estimate and continuation. In particular every multiple of the chosen $v$ has such a neighborhood.

Let $Z(f)=\sup_j 2^{-j}\|\Delta_j f\|_\infty$. This is a continuous norm on $H^s$ by Bernstein at low frequencies and Sobolev regularity at high frequencies. Compactness of the unit sphere gives $\min_{|e|=1} Z(v\cdot e)>0$. For any $M>0$, $\epsilon>0$ and $q>2$ (including infinity), take a sufficiently large multiple of $v$ and then use (7) within its open neighborhood of global data. We obtain **global** smooth unforced solutions with
$$
 a\in C_c^\infty,\quad a_3=0,\quad
 \|a\|_{\dot B^{-1}_{\infty,q}}<\epsilon,\qquad
 \inf_{|e|=1} Z(u(T)\cdot e)> M
$$
at arbitrarily short prescribed positive times. The strict last inequality persists on a time neighborhood, and $Z(f)\lesssim\|f\|_{\dot H^{1/2}}$ by Bernstein. Large generation in all directions is therefore compatible with smooth global evolution. The initial horizontal half-derivative norm is not small. There is no contradiction with the usual small-data theorems.

### 3. Scope of the comparison

[Chemin, Zhang and Zhang](https://arxiv.org/abs/1509.01952) motivate an initial one-component question distinct from their time-integrated criteria. [Barker, Prange and Tan](https://arxiv.org/abs/2302.02836), Theorems A and A′, already show periodic symmetry breaking and inflation in the third and even all directions from zero third component. The construction here asks for a **specified terminal field** in strong spatial norms on the whole space and exact finite observations. It uses separated-frequency interactions familiar from [Bourgain and Pavlović](https://arxiv.org/abs/0807.0882) and [Cheskidov and Dai](https://arxiv.org/abs/1212.3801), a short-lived cubic corrector, and a positive horizontal stress cone. The global examples use the known regularity of the target flow. No priority for the frequency mechanism or for component generation alone is asserted.

This is a proposed partial result. It provides neither an open set of unforced blowups nor a proof that every admissible datum with one small component is globally regular. It does not rest on a forced singularity construction.

### 4. A stronger conditional exclusion, including exceptional families

It is enough that the hypothetical breakdown set contain a *continuous graph over a finite-codimensional subspace*. Precisely, split $H^s_\sigma=X\oplus Y$ topologically with $\dim Y<\infty$, fix a state $v$, and let $\Phi$ be continuous on a neighborhood of $0$ in $X$ into $Y$ with $\Phi(0)=0$. Suppose that
$$
 v+x+\Phi(x)
$$
all give finite-time breakdown for small $x\in X$. No open set of breakdown in the full space is required.

Indeed apply the continuous-family construction of §4 of [the theorem](range.md) to approximate $v+y$ uniformly for $y$ in a small simplex in $Y$ around zero. Write $e(y)=u_{a(y)}(T)-v-y$ for the resulting continuous error. Let $\pi_X,\pi_Y$ be the two bounded projections. The map
$$
 y\ \longmapsto\ \Phi(\pi_X e(y))-\pi_Y e(y)
$$
takes the simplex into itself by continuity at zero and a sufficiently small uniform error. A fixed point gives precisely a state on the graph. The case $Y=0$ is already §1. One may also hit any regular finite-dimensional level set near a submersion point by the implicit function theorem. This argument permits a conditional reduction when a hypothetical blowup scenario has finitely many unstable parameters but it only applies if the required graph really exists in the stated **unforced** whole-space data space.

### 5. Reference distinctions

[Palasek](https://arxiv.org/abs/2509.18595) studies arbitrary norm growth with control of a periodic initial $BMO^{-1}$ norm. No such uniform control is obtained from (7). [The public AIM question](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/351-can-one-small-initial-velocity-component-prevent-navierstokes-blow-up.md) specifies initial smallness, while [Yu's conditional reduction](https://arxiv.org/abs/2606.11720) concerns local spacetime conditions and additional assumptions. Our reduction does not establish its hypotheses.
