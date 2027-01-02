# Fixing the normal observer by the ingoing optical tensor

[Main definition](proof.md) · [Limits](limits.md) · [Examples](tests.md)

## 1. Conventions and a variational rule

Let $S$ be smooth, connected, closed, spacelike and oriented, with future and outside specified. Use signature $(-+++)$. Write $g_S$ for the metric, $R^2=|S|/(4\pi)$, $\gamma=g_S/R^2$, and use area averages $\langle\ \rangle$. Start in any smooth oriented normal frame $(n,\nu)$, timelike unit future and spacelike unit outward. Such a frame exists by time orientation and the coorientation. Set
$$
 h_{ab}=g(\nabla_a\nu,e_b),\qquad K_{ab}=g(\nabla_a n,e_b),\qquad
 Z_a=g(\nabla_a n,\nu),
$$
$$
 X=R g_S^{-1}(h+K_T),\qquad Y=R g_S^{-1}(h-K_T),\qquad
 x=\tfrac12\operatorname{tr}X,\quad y=\tfrac12\operatorname{tr}Y .
$$
Here $K_T$ is the tangential block. Matrix norms of $X,Y$ are Hilbert-Schmidt. Boosting by $f$ sends $n$ to $\cosh f\,n+\sinh f\,\nu$, and $\nu$ to $\sinh f\,n+\cosh f\,\nu$. Direct differentiation gives
$$
 X_f=e^f X,\qquad Y_f=e^{-f}Y,\qquad Z_f=Z+df.                  \tag{1}
$$

**Postulate.** Minimize $\langle|Z_f|_\gamma^2\rangle$ subject to $\langle|Y_f|^2/2\rangle=1$ whenever $Y\not\equiv0$. This fixes both the varying part and the constant of the rapidity. It prioritizes future ingoing light. In particular one need not balance two light rays when the outgoing one ceases to expand.

The null normals are normalized to have inner product $-2$. For $k=n_f-\nu_f$ the optical endomorphism on the cut is $-Y_f/R$. Extend by affinely parametrized orthogonal null geodesics locally. The Jacobi equation for a transverse Jacobi matrix $J$ gives $(J'J^{-1})'= -{\cal R}-(J'J^{-1})^2$. Taking the trace on the initial twist-free cut gives $k(\theta_k)=-\operatorname{Ric}(k,k)-|Y_f|^2/R^2$. Thus the prescribed average of the geometric focusing term is the value $2/R^2$ on a round sphere at rest in Minkowski space. This is a convention about the affine scale. It uses both shear and expansion with the relative coefficient in the focusing equation. It prescribes neither the Ricci term nor the pointwise expansion. Compare the positive-expansion normalizations in [Roesch, §1](https://arxiv.org/abs/1609.02875).

**Solution.** With $\Delta=\operatorname{div}\nabla$ on $\gamma$, solve
$$
 \Delta h_0=-\operatorname{div} Z,\quad \langle h_0\rangle=0,\qquad
 c=\tfrac12\log\langle e^{-2h_0}|Y|^2/2\rangle,\qquad f=h_0+c.       \tag{2}
$$
For the co-closed step on horizons see [Lovelace et al., equations (20)-(25)](https://arxiv.org/pdf/1411.7297#page=4). The divergence integrates to zero. Elliptic inversion on mean-zero functions gives a smooth $h_0$. Since $Z+dh_0$ is divergence free, the excess objective for any competitor is exactly $\langle|d(f_{\rm comp}-h_0)|^2\rangle$. Connectedness reduces equality to constants and the constraint fixes the constant. From an initial boost $w$ the new solution has $h_0'=h_0-w+\langle w\rangle$ and $c'=c-\langle w\rangle$. Hence the final frame is the same. Smooth dependence follows by elliptic inversion with the constant projection added and positivity of the integral. There is no lower bound required on either pointwise expansion.

If $Y\equiv0$ and $X\not\equiv0$, apply the same minimization with the other ray, so $c=-\tfrac12\log\langle e^{2h_0}|X|^2/2\rangle$. If both tensors vanish identically, keep $Z+dh_0$ and the two zero tensors. The constant is immaterial to all data used by [the definition](proof.md), including the observer speed, since then $\nabla_a n_f=(Z+dh_0)_a\nu_f$. No physical choice of one absolute normal can be extracted at this stabilizer. These clauses specify the output also on the exceptional strata.

## 2. Maximality of the regular domain

Consider smooth first and second form data and the normal connection, in local normal frames, with time and outside fixed. A continuous finite observer rule corresponds to a continuous rapidity function of these data, equivariant by subtraction of the initial boost. The open invariant domain $Y\not\equiv0$ is maximal by inclusion for the existence of such a rule.

Indeed, suppose one adds a point $(X,0,Z)$ with $X\not\equiv0$ at fixed metric. Fix any smooth $Y_0\not\equiv0$. For $0<t<1$ the data
$$
 (X,tY_0,Z)\quad\text{and}\quad(tX,Y_0,Z)
$$
are related by $\log t$. Both have limits in the enlarged domain. The two selected rapidities must differ by $-\log t$, contrary to convergence even at one surface point. At the double zero a nontrivial constant stabilizes the data, already contradicting equivariance. This argument applies to any rule on a domain containing this entire chart. There are other incomparable charts. This extends the round two-end obstruction of [the earlier observer note, O4](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/observers.md).

The data used in this argument are genuine surface germs. In an inward collar $s\le0$ take the spatial metric $ds^2+g_S+2s h$ near zero, prescribe smooth $K$ with the indicated tangential and mixed blocks there and use the spacetime metric $-d\tau^2+g+2\tau K$ near $\tau=0$. One can extend the spatial metric by interpolation with a metric on a handlebody and extend $K$ by cutoff. This realization asserts no general energy inequality. For a strict dominant-energy version start at the equator of a unit round hemisphere in the static product. Its Einstein tensor in an orthonormal frame has density $3$, pressures $-1$ and no flux. Replace the linear spatial metric by the background plus the collar perturbation $2s h$ with fixed smooth cutoff. Sufficiently small fixed $X,Y_0,Z$ realize both paths and both endpoints by uniformly small smooth perturbations, preserving strict dominance. Thus even near regular matter data a single continuous finite selector covering both ends is unavailable.

This obstruction concerns observers. It does not by itself imply discontinuity of a scalar measurement. A separate [measurement obstruction](interface.md) proves an actual discontinuity of this prescription.
