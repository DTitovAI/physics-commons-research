# Continuous vanishing-viscosity limits and escape from the small chart

**Denis Titov · Independent researcher · [PC-5167](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5167)**

## 1. What follows for viscosity

Take the smooth strictly hyperbolic two-component system in the question. Both characteristic integral curves have nonzero curvature at the reference state. In fact the selection argument requires only local strict hyperbolicity and smoothness. Neither curvature nor any bound on the directional derivative of speed enters the proof. Use the ordinary identity viscosity, periodic data, local strong spacetime $L^1$ convergence at positive times and a **continuous** weak limit with the prescribed continuous initial trace, as in the question. The viscosity sequence itself need not converge uniformly, be equicontinuous, or have bounded variation.

Choose a ball $B_R$ centred at zero small enough for the entropy argument in Sections 1–5 of the companion paper *Continuous entropy solutions on a small state ball conserve every entropy* (PC-2732, linked in the submission) and inside a chart where [reconstruction](reconstruction.md) applies. Take the chart there a little larger so all tests needed on $B_R$ extend to it. Fix
$$
 0<r_0<r_1<r_2<R .
$$
Choose the data so small that the rectangle spanned by the initial ranges of the two Riemann coordinates has closure strictly inside $B_{r_0}$ in physical state variables. The smallness threshold is uniform over these data.

**Theorem.** All continuous limits in the question agree, subject to the following sufficient condition on each realizing sequence $v_n=u^{\nu_n}$. On each compact positive-time slab, the nonnegative measures
$$
 \beta_n=\mathbf1_{\{r_1\le |v_n|\le r_2\}}
       \big(|\partial_x v_n|+\nu_n|\partial_x v_n|^2\big)\,dt\,dx
 \tag{7}
$$
admit a subsequence converging weakly as finite measures to a measure carried by a set of $\sigma$-finite one-dimensional Hausdorff measure. The zero measure is allowed. It suffices to check this up to any proposed first contact of the **limit** with $\partial B_{r_0}$. The subsequence can depend on the slab and on the realizing sequence. In particular the answer is affirmative for approximants confined to a sufficiently small state neighbourhood, without any additional compactness assumption on their derivatives.

The result includes regimes in which the excursions carry nonzero mass on countably many Lipschitz paths. It imposes no bound on what the approximants do beyond $B_{r_2}$ in the first formulation. It also yields the reconstruction, stability of integrated observables and necessary mean-speed and cycle tests of the companion calculation in [reconstruction.md](reconstruction.md).

## 2. Passing the inequality through excursions

On a slab where $u$ takes values in $\overline B_{r_0}$ let $(P,Q)$ be any smooth entropy pair on $B_R$ with convex density there. Cut both members off by one smooth state function equal to one up through radius $r_1$ and zero from $r_2$ out, writing tildes for the extensions by zero. Along the classical approximants
$$
 \partial_t\widetilde P(v_n)+\partial_x\widetilde Q(v_n)
 =\nu_n\partial_{xx}\widetilde P(v_n)
 -\nu_n D^2\widetilde P(v_n)[\partial_x v_n,\partial_x v_n]
 +(D\widetilde Q-D\widetilde P\,Df)(v_n)\partial_x v_n .
$$
The last term has support in the annulus, as does the possible positive part of the preceding quadratic term. Their sum is bounded above as a measure by $C_{P,Q}\beta_n$. Both cutoffs are bounded and Lipschitz, so passage to distributions only requires the stated convergence. The first term on the right goes to zero against smooth tests, with no bound on derivatives of the sequence. Thus
$$
 \mathcal D(P,Q)=\partial_t P(u)+\partial_x Q(u)\le C_{P,Q}\beta .
 \tag{8}
$$
In particular the left side is locally a signed Radon measure, since its difference from the dominating measure is a distribution of one sign.

**A continuous divergence which is a measure cannot charge sets of finite length, even nonrectifiable ones.** Here are details. For $\xi=\operatorname{div} F$ with $F$ continuous in a planar open set, let $K$ be compact of finite $\mathcal H^1$ measure. Cover it by finitely many balls centred on $K$ of radii below $\delta$ with total radii at most $C(1+\mathcal H^1(K))$, using a countable cover and compactness. Use smooth functions equal to one on the balls, supported in the doubled balls, between zero and one, with gradients bounded by $C/r_j$. Take their maximum $\psi_\delta$, a valid Lipschitz test by smoothing. To use different constant values of the field in different balls, write this maximum as a sum of nonnegative increments, adding the balls in **decreasing radius order**. For the increment from ball $j$, the previous maximum has Lipschitz constant at most $C/r_j$, so the increment has gradient bounded by $2C/r_j$ and support in the doubled ball. In its pairing subtract the constant $F$ at its centre. Summing gives
$$
 \left|\int\psi_\delta\,d\xi\right|
 \le C\omega_F(2\delta)\sum_j r_j\longrightarrow0 .
$$
Dominated convergence gives $\xi(K)=0$. The same argument on compact subsets and inner regularity of the Jordan parts gives $|\xi|(K)=0$ and the conclusion extends to $\sigma$-finite Borel sets by regularity. Local coordinates suffice on the torus.

Apply this to (8). Its positive part is both dominated by $C_{P,Q}\beta$ and null on the carrier of $\beta$. Thus $\mathcal D(P,Q)\le0$. All smooth convex entropy inequalities hold in the interior, even though no global convex extension of a local entropy pair was assumed.

By the companion entropy argument the continuous limit now conserves all smooth pairs required for (2) in reconstruction.md. In particular the proof there applies to either limit separately. On every time interval before first contact the two invariant ranges are transported exactly by (6). By continuity the same holds at a finite first contact, contradicting the choice of the initial rectangle. This proves global confinement of the **limit**, and then uniqueness on every finite strip by (3) and (4). No control at the parabolic initial layer is used. If the approximants themselves stay in the small ball one can omit the cutoffs and obtain the entropy inequalities directly. $\square$

## 3. A derivative-free test, and the remaining obstruction

If the approximants stay in a fixed compact subset of the system domain on each compact positive-time slab, one can use instead of (7) the occupation measure
$$
 \gamma_n=\nu_n^{-1}\mathbf1_{\{r_1\le |v_n|\le r_2\}}\,dt\,dx.
 \tag{9}
$$
Indeed, on a slightly larger slab there is a bound $|v_n|\le H$, $\|Df(v_n)\|\le A$. At any interior time take the preceding interval of length $h=\alpha\nu_n$. Starting at its left endpoint, let $B=\sup_{0<s\le h}\sqrt{\nu_n s}\|\partial_x v_n(s)\|_\infty$ in elapsed time. In the heat formula use the forcing $-Df(v_n)\partial_x v_n$ and the first derivative kernel bound $1/\sqrt{\pi\nu_n s}$, by periodization of the line kernel. Since $\int_0^s (s-\tau)^{-1/2}\tau^{-1/2}\,d\tau=\pi$, we get
$$
 B\le H/\sqrt\pi+A\sqrt{\pi\alpha}\,B .
$$
Choose $\alpha>0$ with the last factor below $1/2$. Evaluating at $s=h$ gives $\|\partial_x v_n\|_\infty\le C/\nu_n$ uniformly on the smaller slab. Hence $\beta_n\le C'\gamma_n$ there. In particular an annular spacetime volume $o(\nu_n)$ suffices. So does $L^1$ convergence at rate $o(\nu_n)$ before contact, since the limiting states have a fixed distance from the annulus.

**Conversely**, if two continuous limits with the same sufficiently small trace disagree, at least one must fail some smooth local convex entropy inequality on a positive-time strip while still small. Otherwise reconstruction prevents first contact and gives equality. Fix a compact slab in the interior containing a witness test for that failure. For *each* intermediate annulus as above, (8) forces positive mass in the interior of the slab outside any proposed carrier of $\sigma$-finite length for every finite weak limit of (7), more precisely
$$
 \beta\ \ge\ C_{P,Q}^{-1}\,\mathcal D(P,Q)^+
$$
there, where the right side is nonzero and vanishes on all such sets. If there is no bounded subsequence the masses diverge. In all cases the liminf of the annular masses is positive, also directly by testing the cutoff inequality. This excludes an explanation based only on bounded concentration along finitely many shock curves.

The original convergence without rate gives $o(1)$ volume in the annulus. It does not by itself give the $o(\nu_n)$ estimate or the concentration property in (9). This gap is about the actual parabolic dynamics outside a small chart. The argument neither constructs a nonunique pair nor proves that the missing bound always holds. The result for [PC-5167](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5167) is partial.
