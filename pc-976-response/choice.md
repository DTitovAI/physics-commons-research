# What selects the normalization, and what still varies?

Use [the sign lemma, Theorem W and notation](proof.md). Fix the supplied normal observer and extending spin structure. Assume the two labelled eigenvalues form a cluster separated from the other labels and $d=\langle|\det\Psi|\rangle>0$. The fields $\Psi$ are area-average orthonormal. These are open conditions, allowing equality of the two levels. There is no lower bound on a null expansion.

## 1. A conditional uniqueness theorem

The alternating product of two spinors measures oriented spin area. For the spectral pair it can vary over the cut. Consider a normalization of the pair by one positive scalar, based on the **total unsigned spin area**. Here are explicit axioms for the local measurement before averaging.

* Each patch contributes the integral of the same nonnegative continuous density $D(P)$ of its two spin columns $P$ in a unit spin frame. It uses no derivatives or extra fields. Unit columns give $D(I)=1$.
* A local spin-frame change preserves the density, $D(TP)=D(P)$ for $T\in SL(2,\mathbb C)$. Simultaneous positive rescaling of both columns by $c$ scales area by $c^2$. A common phase leaves the reading unchanged.

**Claim.** Under these hypotheses $D(P)=|\det P|$ uniquely. Indeed for invertible $P$ a choice of square root gives $P=\sqrt{\det P}\,T$ with $\det T=1$. Continuity handles singular $P$. Requiring unit area-average density rescales the orthonormal columns by $\sqrt a$, $a=1/d$, so the corresponding quadratic form scales by $a$. A right unitary change of basis preserves $d$. The axioms refer to local frames of an already specified pair. Recomputing the selected pair after changing the observer is a different operation.

There are two reasons to consider these assumptions. Parallel transport of spacetime spinors preserves the alternating form, and area integrals add over disjoint detector patches. The rule keeps unsigned area when complex phases vary. On a parallel pair the scalar is forced independently by the weak-field test, by [Theorem W](proof.md). Constancy of the alternating pairing already occurs in the holomorphic spinor literature. We use an integral of its absolute value for a generally nonparallel spectral plane. These assumptions select a normalization, leaving the choice of the plane and the nonlinear response open.

## 2. Two calibrated observables

Put
$$
 H_a(x)=\frac{a^2+(x-a)|x-a|}{2}.
$$
Use either the **signed** readings $q_j=H_a(u_j)$ or the **residual** readings
$$
 q_j=H_a(X_a(u_j,v_j)),\qquad
 X_a(u,v)=\begin{cases}
 u & u\le v,\\
 u-\dfrac{(u-v)^2}{u-v+\beta w} & u>v,
 \end{cases}
 \qquad w=v\left(\frac{u+v-2a}{u+v+2a}\right)^2,
 \quad 0<\beta\le1 .
 \tag{9}
$$
This uses the interpolation of [C](README.md) with the new scale $a$. Sort the two readings increasingly and take $M$ with eigenvalues $R q_{(j)}$ in the ordered signed axes, using the polar frame of P near flat backgrounds and at infinity. For an internal degeneracy with unequal outputs choose an extra orthonormal axis convention as in P. The scalar conclusions need no axes. Put $E=\operatorname{tr}M/2$ and $m=\sqrt{\det M}$ under DEC.

We have $H_a(0)=0$, $H_a'=|x-a|$ and strict increase. When $u>v\ge0$, $X_a$ lies between $v$ and $u$, and is zero precisely at $v=0$. Thus both rules give positive semidefinite matrices under DEC. The signed rule has exactly the signed zeros of P. The residual rule has the zeros of C on the common domain. Both vanish on the bounded flat graphs of W. For any Minkowski cut with two independent parallel traces in the indicated lift and where (9) is defined, the residual rule vanishes provided the signed inputs are nonnegative. In particular this holds for a flat spin filling. No claim of spectral separation on every flat cut is required.

**Weak response.** Near the bounded flat graph $v_j\ge u_j$ as proved in W. Hence for small perturbations both rules have $q_j=a u_j-u_j^2/2$ and pass test (3). On the ellipsoid path of [E](response.md) the two eigenfunctions are the unchanged ambient constants, $d=1$, and both give $R(\eta-\eta^2/2)$ exactly for small $\eta$. This restores the slope one in (7). No second-order equality to the integrated proper energy is asserted.

**Stability and infinity.** For area-average orthonormal pairs on a fixed measured surface the determinant inequality gives
$$
 |d(\Psi)-d(\widetilde\Psi)|\le
 \|\psi_1-\widetilde\psi_1\|_2+\|\psi_2-\widetilde\psi_2\|_2 .
$$
Transport through varying metrics using the unitary density factor, whose square in the determinant exactly converts the measure. Thus $a$ is locally Lipschitz under smooth uniformly elliptic variations with a cluster gap and $d$ bounded below, by spectral projection and polar transport. The interpolation is locally Lipschitz on bounded nonnegative inputs for fixed $\beta>0$ by (9), including at the join. Indeed $x^2/(x+y)$, extended by zero at the origin, has bounded first derivatives off the origin on the nonnegative quadrant. There is no uniform estimate as the gap or $d$ collapses.

At the [two ends of P §6](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md), use exactly the asymptotically Cartesian slice frame and the indicated Bondi cut frame with the specified regularity, convergence and trial axes. There $RF$ differs from $D_\omega-I$ in $H^1\to L^2$ norm by $O(1/R)$. Thus $u_j=O(1/R)$ and the pair differs from the Cartesian one by $O(1/R)$ in transported $L^2$. Consequently $d=1+O(1/R)$. Again (1) makes the cutoff inactive. Hence $M-M_0=O(1/R)$ and the ADM and Bondi–Sachs four-vector limits follow from P in those frames. We claim no limits for unconstrained boosts.

At a round double marginal cut ($h=K_T=0$, $Z=0$), the pair is also Cartesian in the sphere trivialization, $u_j=1$ and $v_j=1$. After an $O(\epsilon)$ perturbation of the normalized metric in $C^1$ and the dimensionless lower order data in $C^0$, both inputs vary by $O(\epsilon)$ by the gap and the singular-value variational principle (the derivative has a uniform elliptic graph estimate). In fact $1-d=O(\epsilon^2)$. Pointwise $\operatorname{tr}(P^\dagger P)/2-|\det P|$ is half the squared difference of the two singular values and is bounded by $2\|P-I\|_{\rm HS}^2$ in the transported Cartesian frame. Integrate and use the polar pair estimate. Since $X_a$ lies between its arguments, both matrices divided by $R$ are $I/2+O(\epsilon^2)$.

## 3. Spherical calibration and its price

On a round sphere let $h=k\gamma/R$, $K_T=b\gamma/R$, $Z=0$, $s_0=\sqrt{1+b^2}$ and $|k|\le s_0$. Then $RF=RD-kI-b\Gamma$ with $RD$ the unit sphere Dirac operator. Its labelled low pairs are $-k\pm s_0$ by anticommutation and continuation from $b=0$. Write $b=\sinh\theta$. For a Cartesian pair $\chi$ with $RD\chi=\chi$, the positive branch is
$$
 \Psi=(\cosh(\theta/2)I-\sinh(\theta/2)\Gamma)\chi/\sqrt{\cosh\theta}.
$$
Indeed $RD$ anticommutes with $\Gamma$, and $\langle\chi^\dagger\Gamma\chi\rangle=0$. The unnormalized boost has determinant one. Hence $d=1/s_0$ and $a=s_0$, even for arbitrarily large $|b|$. To check the residuals, expansion of the derivative using Lichnerowicz gives
$$
 2R^2\mathcal A^*\mathcal A=2(RD)^2-I+(k^2+b^2)I-2kRD+2kb\Gamma .
$$
On $(RD)^2=n^2 I$ the smaller eigenvalue is $(\sqrt{n^2+b^2}-|k|)^2+n^2-1$, minimized at $n=1$ with multiplicity at least two. Therefore $v_1=v_2=s_0-|k|$, $u_1=u_2=s_0-k$.

For $k\ge0$ the two rules give $m=E=R(1+b^2-k^2)/2$, the [Misner–Sharp value](https://arxiv.org/pdf/gr-qc/9408002#page=4). For $k<0$ the residual rule still gives it since $u+v=2a$ and $w=0$. The signed rule gives $R(1+b^2+k^2)/2$. At $k=-1,b=0$ it gives $R$, while the residual rule gives zero.

There is a conditional selection of the signed branch. Consider independent channels with a common response $Q(a,x)$ depending only on the normalization and one signed level. A uniform displacement $h\mapsto h-\eta\gamma/R$ shifts $x$ by $\eta$ and leaves the eigenfunctions, hence $a$, unchanged. Every $a\ge1$ and $0\le x\le a$ occurs on an outward round ball as in [E §3](response.md), including the equator and the vacuum endpoint. Thus exact spherical matching **forces** $Q=ax-x^2/2$ on that entire wedge. If the increment is required to be nonnegative and to have the magnitude of the round shell derivative on either orientation, $\partial_x Q=|a-x|$, then $Q=H_a$ also beyond it by integration. The magnitude and monotonicity choice on the inward branch is an extra postulate. Signed spherical matching there would require the opposite derivative. We give no physical theorem requiring independent channels.

## 4. Rigidity and remaining freedom

For the signed rule, zero mass implies a bulk Sen-parallel spinor. Zero energy implies two, with no expansion assumption. This follows from the inclusive index bound in [§1](proof.md). Strict DEC somewhere excludes either zero. Two parallel columns force vanishing curvature of the Sen connection. In its faithful two-spinor representation this is the flat Gauss–Codazzi system, giving local realizability of the initial data in Minkowski space (integrate a parallel Lorentz frame and its closed solder form on simply connected patches). Global injectivity does not follow from this argument.

Here is a sharper logical test. It shows how little the checks alone determine **even if one insists on a local converse for zero mass**. In the supplied observer fix $\tau>0$ and replace the signed matrix by
$$
 M_\tau=E I+\frac{M-E I}{1+\tau(E/R)^2}.
 \tag{10}
$$
This keeps the energy and shrinks the measured spatial momentum. It is an explicit alternative measurement. There is no assertion that the modification is a change of Lorentz frame or that it obeys a particular flux law. For $E>0$ it is positive definite since the old momentum magnitude is at most $E$. Therefore zero mass forces $E=0$ and hence the two parallel spinors and local flat realization above. The absolute correction is at most $\tau E^3/R^2$, so it keeps (3), both aligned limits, and all signed round values. It sacrifices a possibly null finite nonzero four-vector and still gives up inward spherical matching.

Different $\tau$ give different masses on actual data. On the Euclidean unit ball use $g_t=(1-t|x|^2)^4g_0$, $K_t=t x_3 g_t$. At zero $\dot\mu=24$, $\dot j=-2\,dx_3$, so DEC holds strictly for small $t>0$ by compactness. Equation (3) gives $J=4I-\sigma_3/3$ and nonzero momentum for small $t>0$. Formula (10) changes that magnitude strictly with $\tau$. Thus even these strengthened tests alone do not give uniqueness. The residual alternative has its own nonuniqueness on time-symmetric surfaces, proved in [the audit](audit.md).

The scope is precise. A local spin-area measurement and an outward response can be selected conditionally. The unrestricted physical selection question remains open. Exact spherical matching on both orientations conflicts even with strict-DEC positivity, by [Theorem S](sides.md).
