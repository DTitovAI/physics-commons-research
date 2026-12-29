# Boundary geometry and matrix estimates

This is part of the [calibration theorem](round.md). The new perturbation statement is in §3. [P], [O], [U] refer to the fixed sources in [the guide](README.md).

## 1. Data, labels and inherited sign

Use signature $(-+++)$ and geometrized units. On a smooth connected closed oriented spacelike two-surface in a time-oriented spacetime take a future unit normal $n$, its outward unit spacelike partner $\nu$, and an oriented tangent orthonormal frame. Write $g$ for the induced metric and
$$
 h_{ab}=\langle\nabla_a\nu,e_b\rangle,\quad K_{ab}=\langle\nabla_a n,e_b\rangle,
 \quad Z_a=\langle\nabla_a n,\nu\rangle .
$$
Here $K_T=(K_{ab})$ is tangential. With Hermitian Pauli matrices set $\Gamma=\sigma_\nu$, $c_a=-\Gamma\sigma_a$, and $D=\sum c_a\nabla^S_a$ for the intrinsic spin connection. On each lift use
$$
 \mathcal A_a=\nabla^S_a+\tfrac12(h_{ab}c_b+K_{ab}\sigma_b+Z_a\Gamma),\quad
 F=\sum c_a\mathcal A_a=D-\tfrac12\operatorname{tr}h
 -\tfrac12(\operatorname{tr}K_T)\Gamma+\tfrac12\sigma(Z).
$$
$F$ is self-adjoint on $H^1$ with compact resolvent. For $P_*=1_{(-\infty,0)}(D+\Gamma/R)$ and $P_t=1_{(-\infty,t)}(F)$ take
$$
 i(t)=\operatorname{ind}(P_*:\operatorname{ran}P_t\to\operatorname{ran}P_*),
 \qquad \alpha_j=\inf\{t:i(t)\ge j\}.
$$
The reference has square $D^2+R^{-2}$. Projection differences are compact by resolvent integration with the cuts in gaps, shifting off any eigenvalues to implement the strict cuts. Adding eigenvectors to the domain increases the count by their number. Thus labels continue through zero, and $0,-1$ mean the two preceding labels even when all four eigenvalues have the same sign. $d_j^2$ are the two lowest eigenvalues of the nonnegative form $\|\mathcal A\psi\|_2^2$ on $H^1$. A given lift and all fields fixed, all of these quantities are unchanged under replacing the filling. Alternatively use all spin structures of Arf invariant zero as in [U, §3]. Every spin filling induces one such structure.

We invoke the sign theorem of [P, §§2–3] in the form of [U, §2]. Its hypothesis is one smooth compact connected oriented spacelike spin filling inducing the chosen lift (or one lift in the set), with
$$
 \mu=\tfrac12(\mathrm{Scal}+(\operatorname{tr}K)^2-|K|^2)
 \ \ge\ |j|,\qquad j=\operatorname{div}(K-(\operatorname{tr}K)g_{\rm bulk})
$$
on that filling. Here $K$ is the bulk second form in the slice frame. The conclusion for that lift is $\alpha_1,\alpha_2\ge0$. To recall the mechanism, the Witten identity gives a nonnegative boundary form $\int\psi^\dagger F\psi$ on traces of solutions of $\sigma_i(\nabla_i+K_{ij}\sigma_j/2)\psi=0$. Allowing only negative traces gives trivial kernel, since zero trace also forces parallelism and then vanishing. The boundary problem has index $i(0)$ by deformation from the reference condition. At the reference condition deform the bulk operator to $K=0$, where Green's pairing vanishes on harmonic traces but the integrated $\Gamma$ form has strict sign on either reference half by the anticommutator $2I/R$. This gives reference index zero, and finite cut changes add the same rank on both sides. Thus $i(0)\le0$. The congruence $G_f^\dagger F_fG_f=F$, $G_f=\exp(-f\Gamma/2)$, preserves kernel dimension along a change of normal frame and hence the count at zero. The cited proofs supply the Fredholm and trace details.

Therefore both maxima $u_j$ are nonnegative. On a Minkowski boundary with the ambient spin lift, both restricted parallel spinors have zero derivative, so both minima $v_j$ are zero. They force zero readings when the lift is induced, also for the set version. These conclusions extend by continuity to the limiting data of §2. No reverse flatness assertion follows.

For (3) on a single lift use the two selected eigenvectors of $F$, ordered by label. If $P$ projects onto this plane and $U$ is the supplied pair of reference trials, take the coordinates $V$ of the isometry $PU(U^\dagger PU)^{-1/2}$ in those eigenvectors, with area-averaged products. Specify the plane and basis at ties and a reference basis if projection loses rank. For multiple lifts one can prescribe a spatial triad and use $V=I$ in that triad as in [U], without identifying spin spaces on different lifts. Directions are relative to those choices.

## 2. One observer convention

A prescribed observer suffices for the construction. To remove the initial normal frame one may instead apply precisely the preliminary reduction of [O, §§O1–O3]. We stop at the balanced frame, without the subsequent nonlinear minimization. Put
$$
 \gamma=g/R^2,\quad X=Rg^{-1}(h+K_T),\quad Y=Rg^{-1}(h-K_T),\quad
 x=\tfrac12\operatorname{tr}X,\quad y=\tfrac12\operatorname{tr}Y .
$$
Write $X_0,Y_0$ for the trace-free parts. A boost of rapidity $f$ sends $(X,Y,Z)$ to $(e^fX,e^{-f}Y,Z+df)$. First boost by the mean-zero solution of $\Delta_\gamma f_0=-\operatorname{div}_\gamma Z$ with $\Delta=\operatorname{div}\nabla$. Recompute $X,Y,x,y$ in that frame. With Hilbert–Schmidt norms set
$$
 W=\frac{(1-xy)^2}{1+(1-xy)^2+y^2|X_0|^2+x^2|Y_0|^2},\quad
 A=x^2/2+W|X_0|^2/4,\quad B=y^2/2+W|Y_0|^2/4 .
$$
If both integrals are positive, boost by $c=\tfrac14\log(\int B/\int A)$ with area measure of $\gamma$. A change of initial frame leaves only a constant boost after the first step. Since $W$ is invariant and $A,B$ scale oppositely, the second step cancels the constant. Zero integral means the corresponding tensor vanishes identically. If either vanishes, keep $Z+df_0$ and set both tensors to zero. This is a constant-boost limit, possibly without a finite realizing observer. It is the limit of the regular formula on smoothly converging data. Indeed near a vanishing tensor $W$ is bounded below, so $e^c$ is comparable to $(\|Y\|_2/\|X\|_2)^{1/2}$. The estimate
$$
 \|X\|_\infty\le C\|X\|_2^{1/2}\|X\|_{H^4}^{1/2}
$$
by interpolation and Sobolev embedding, and its counterpart for $Y$, show uniform convergence to zero of both rescaled tensors, also at a double zero. For instance $e^c\|X\|_\infty\le C\|Y\|_2^{1/2}\|X\|_{H^4}^{1/2}$. Reconstruct the forms by the inverse linear relations. The rule fixes data for measuring mass and energy without minimizing either of them.

## 3. Quadratic stability without a simplicity hypothesis

Work on a sphere with area-normalized metric $\gamma$. Assume that in a smooth identification the sum of the $C^6$ norms of $\gamma-\omega,X,Y,Z$ is at most $\delta$ for the unit round metric $\omega$. The conclusion holds in this frame, or after §2, also when the balancing constant is unbounded. Indeed the first boost has gradient and value $O(\delta)$ in $C^4$ by elliptic estimates. Near zero the interpolation bound in §2 makes the two balanced tensors $O(\delta)$ uniformly. The metric is unchanged. It suffices to handle an arbitrary Hermitian multiplicative perturbation $L$ of size $O(\delta)$ in $RF=D_\gamma+L$ and the corresponding $O(\delta)$ changes to the derivative coefficients.

Identify spinors by the symmetric metric map, spin lift and square root density adjustment. The signed operator differs from $D_\omega$ by $O(\delta):H^1\to L^2$. The same graph estimate holds for the derivative against the intrinsic round derivative, identifying the cotangent targets as well. Consequently $u_j,v_j=1+O(\delta)$. For the first claim use the isolated cluster at $+1$. For the second apply min-max in both directions to the norm of the derivative, using equivalence of its graph norm with $H^1$ and the round value $1/\sqrt2$ for both lowest singular values.

The sharper fact is
$$
 s=1+O(\delta^2).
$$
To see this, take the traces of the two clusters near $\pm1$ separately. Small fixed circles around those points give the traces by integrating $z(z-RF)^{-1}$ divided by $2\pi i$. The indices agree with the continued pairs. Under the above identifications the first-order operator coefficients depend smoothly on the metric and its first derivatives. Resolvent expansion on the circles has a quadratic remainder in the $H^1\to L^2$ perturbation norm, using bounded $L^2\to H^1$ resolvents. For the traces one can first project a fixed orthonormal pair onto each cluster and use the inverse square root of its Gram matrix. This gives smooth two-dimensional compressions, so no trace estimate on an infinite-rank resolvent is needed. The derivative of a cluster trace at a scalar block is the trace of the compressed derivative.

* For the metric contribution alone, the two positive eigenvalues are at least one by the sharp sphere Dirac inequality $\lambda_1^2\,\mathrm{area}\ge4\pi$ [D]. The negative ones are their opposites by chirality. Thus the difference of traces has a minimum at the round metric on the area-normalized metrics. Its first variation vanishes. Equivalently normalize the area along the straight metric interpolation before taking the derivative.
* For any multiplication $L$, both round eigenspaces have a pointwise unitary basis in area-average normalization. The $+1$ pair consists of Killing spinors, which are parallel for $\nabla^\omega_a+c_a/2$, a unitary connection. Multiplication by $\Gamma$ gives the opposite pair. Hence the compressed traces both equal the area average of $\operatorname{tr} L$, and cancel exactly to first order.

The argument is uniform for these $L$ because it uses only the sup norm. Formula (1) of the [paper](round.md) places both intermediate values within $O(\delta)$ of one. Thus (2) yields $q_j=1/2+O(\delta^2)$ even at the switches. In any axes,
$$
 \|M/R-I/2\|_{\rm op}=O(\delta^2),\qquad
 |m/R-1/2|+|E/R-1/2|+|\mathbf P|/R=O(\delta^2).
$$
For round $k=t,b=0$ the scalar difference is exactly $-t^2/2$. This proves sharpness in the indicated norm. We claim this estimate at the double marginal round data, without a uniform estimate about every marginal surface.

## 4. End comparison

Use exactly the two families of [P, §6] with their aligned trials. At spatial infinity these are coordinate spheres with $g_{\rm bulk}=\delta_{\rm Eucl}+O_2(r^{-1})$, $K=O_1(r^{-2})$ and convergent ADM fluxes, in the slice frame. At null infinity they are Bondi area cuts with angular metric $r^2(\omega+C/r+O(r^{-2}))$, $U=1+O(r^{-2})$, $V_{\rm Bondi}=1-2m_B/r+O(r^{-2})$, $W_{\rm shift}=w_B/r^2+O(r^{-3})$ in the notation and null frame of [P], including the two angular derivatives and one scaled radial derivative there. These give $R=r+O(1)$, $\gamma-\omega=O(r^{-1})$ in $C^1$, $x,y=1+O(r^{-1})$ and $Z=O(r^{-1})$ in angular norm.

For the optional reduction, $f_0=O(r^{-1})$ in $W^{1,q}$ for any fixed finite $q>2$ by the divergence equation, hence in sup norm. Also $W|Y_0|^2\le(1-xy)^2/x^2$ and the symmetric bound holds for $X_0$. Hence $c=O(r^{-1})$ even in the presence of shear. The transformed $RF$ is $D_\omega-I+O(r^{-1}):H^1\to L^2$, since multiplication by $df_0$ has that bound by Hölder and two-dimensional Sobolev embedding. Use the same physical trial sections, whose transformed components are $G_{f_0+c}U$.

The clusters at $0$ and $-2$ are both double. Their perturbations are $O(r^{-1})$, giving $s=1+O(r^{-1})$ and $u_j=O(r^{-1})$. The zero cluster is nearest in modulus. Since $\|F\psi\|\le\sqrt2\|\mathcal A\psi\|$, the ordered moduli of its two levels are bounded by the corresponding $v_j$ in dimensionless units. In particular $u_1\le v_1$ (automatic if negative) and $u_2\le v_2$. Formula (1) is inactive. In the same polar axes, writing $M_0$ for the previous matrix in the frame being used,
$$
 M=sM_0-\frac{M_0^2}{2R},\qquad M-M_0=O(r^{-1}).
$$
For the optional reduction $M_0$ itself changes by $O(r^{-1})$ from the aligned old matrix. Indeed [P, (6)] applies since the trials differ in $H^1$ by $O(r^{-1})$ and the polar proof there uses just the graph bound. Its integrated form is unchanged by the boost congruence. This also follows from [O, calibration (O7)].

Thus the ADM and Bondi–Sachs four-vector limits follow from [P, §6], under those assumptions. The end result here is a comparison theorem. The original flux identifications remain inputs.
