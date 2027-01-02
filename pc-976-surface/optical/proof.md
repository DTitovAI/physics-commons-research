# A surface-fixed optical observer and one spectral four-momentum

[Overview](README.md) · [Observer](observer.md) · [Infinity](limits.md) · [Strong fields](tests.md) · [Second variation](variation.md)

## 1. Result and domain

**Theorem.** On every smooth connected closed oriented spacelike surface with future and outside in four spacetime dimensions, the prescription below gives a finite Hermitian energy-momentum matrix in reference axes. The input consists of the intrinsic metric, two second forms and normal connection, modulo changes of normal frame. The rule selects the normal from these data wherever at least one null second form is not identically zero. In the exceptional case the unfixable constant has no effect on the output. Reporting spatial components requires axes. There is no supplied time observer, reference embedding, optimization over fillings or division by a local expansion.

* For a compact connected oriented spacelike filling with this boundary and dominant energy condition (DEC), the matrix is positive semidefinite. It vanishes for a compact spacelike Minkowski filling.
* In spherical symmetry the energy and mass equal the Misner-Sharp value whenever that value is nonnegative, including both signs of the spatial radial derivative and trapped and marginal spheres.
* In the asymptotically Euclidean and Bondi frames with the falloff in [the limit theorem](limits.md), the full matrix tends to ADM and Bondi-Sachs respectively. The comparison estimate is uniform in **arbitrarily large constant rapidities**, even ones depending on radius. No asymptotic shear suppression is imposed in the optical normalization.
* The [dynamical tests](tests.md) include nonspherical strict-DEC cuts with expansions of mixed sign. The normal depends smoothly on the open chart where the ingoing optical tensor is not identically zero. The energy and invariant mass are continuous there on isolated spectral pairs. Continuity at exterior ties is left open. There is an [actual jump when the entire ingoing tensor vanishes](interface.md), even along a smooth tube in strict-DEC spacetime.

This is a construction with specific measurement postulates. It does not establish universal physical uniqueness, a converse flatness theorem, or agreement with every quasi-local extension law.

## 2. One definition

Use the [optical rule (1)-(2) and its exceptional clauses](observer.md) first. All tensors below are in that resulting frame. Denote by $D$ the intrinsic diameter and by
$$
 L_*=\max_{z\in S,\,|v|=1}\sqrt{|K_T(v,\cdot)|^2+Z(v)^2},
 \qquad B=\sqrt{\cosh(D L_*)}                                      \tag{1}
$$
the maximum proper speed of the observer field along unit surface curves and the corresponding bound. Lengths here use $g_S$. We work in $G=c=1$ units.

Use all intrinsic spin structures $\sigma$ on $S$ (one on a sphere, $2^{2g}$ at genus $g$, by the $H^1(S;\mathbb Z_2)$ torsor). Within each lift use Hermitian Pauli multiplication $\sigma_i$, $\Gamma=\sigma_\nu$, $c_a=-\Gamma\sigma_a$, $D_S=\sum c_a\nabla^S_a$. The area inner product is divided by $|S|$. Define
$$
 {\cal A}_a=\nabla^S_a+\tfrac12(h_{ab}c_b+K_{ab}\sigma_b+Z_a\Gamma),\qquad
 T=R\sum c_a{\cal A}_a
 =R(D_S-\tfrac12 H I-\tfrac12 L\Gamma+\tfrac12\sigma(Z)),
 \quad H=\operatorname{tr}h,\quad L=\operatorname{tr}K_T .
$$
The index and residual inputs follow [P, §§2-5](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). Use $P_*=[RD_S+\Gamma<0]$, $P_t=[T<t]$, with spectral projections and strict cuts. Set for $j=1,2$
$$
 i(t)=\operatorname{ind}(P_*:\operatorname{ran}P_t\to\operatorname{ran}P_*),
 \qquad u_j=\inf\{t:i(t)\ge j\},\qquad
 v_j=\sqrt2 R\min_{\dim W=j}\max_{0\ne\psi\in W}
             \frac{\|{\cal A}\psi\|}{\|\psi\|}.                         \tag{2}
$$
Use $H^1$ trial spaces. Take normalized orthogonal eigenvectors in the two labelled slots and write their columns as $\Psi$. With endpoint ties maximize over allowed orthonormal choices. Put
$$
 d=\max_\Psi\langle|\det\Psi|\rangle,\qquad
 a=\frac{1}{\max(d,B^{-1})},\qquad
 H_a(w)=\frac{a^2-(a-w)_+^2}{2}.                                    \tag{3}
$$
Use $H_a(w)=aw-w^2/2$ for $w\le a$ to avoid large cancellation. All quantities in (2)-(3) except $B$ can depend on the lift. Combine the signed and residual information over the lifts by
$$
 S_j=\max_\sigma H_{a_\sigma}(u_j^\sigma),\qquad
 b_j=\min_\sigma H_{a_\sigma}(v_j^\sigma),\qquad
 q_j=S_j-\max_{i\le j}(S_i-b_i)_+ .                                 \tag{4}
$$
The maximum for $S$ uses the fact that a DEC filling provides at least one admissible lift. The minimum uses the fact that two parallel traces in any lift suffice to impose a vanishing upper bound. This adapts [the spin-structure construction, §3](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/proof.md).

**No new splitting.** The residual test can reduce a splitting of the signed response but may never enlarge one or reverse its order. We retain the greatest possible readings subject to this and the upper bounds. Indeed $S_1\le S_2$, $b_1\le b_2$ and (4) says
$$
 q_1=\min(S_1,b_1),\qquad q_2=\min(S_2,b_2,q_1+S_2-S_1).
$$
Each term of the second minimum is at least $q_1$. The pair is the componentwise largest one satisfying $q_j\le\min(S_j,b_j)$ and $0\le q_2-q_1\le S_2-S_1$. In particular it cannot produce a preferred direction by splitting an unresolved doublet. Independent minima would not guarantee this algebraically. For instance inputs $S_1=S_2=1$, $b_1=1/4$, $b_2=3/4$ would split, a test of the rule without a geometric realizability claim.

**Axes.** Write the readings as an endomorphism of a two-dimensional complex Hilbert space. On the regular sphere branch this is the labelled spectral plane with the two readings in its eigendirections. Here is an explicit convention even for higher genus and ties. If $q_1<q_2$ then $S_1<S_2$. For slot $j$ take the direct sum $V_j$ of the full eigenspaces at $u_j^\sigma$ over the lifts attaining $S_j$. These spaces are orthogonal in the direct sum over lifts. A shared eigenvalue in the same lift would give equal $S_j$. Use $\det V_1\oplus\det V_2$ with $\det V_j=\bigwedge^{\dim V_j} V_j$ equipped with its induced Hilbert metric. These are lines even at an exterior tie. On a sphere with simple selected levels they are precisely the two eigenlines. This convention attaches one axis to each active block without picking a vector inside a repeated eigenspace. It asserts no identification of such a determinant line with a local spacetime spinor. For equal outputs use a scalar on a two-dimensional space, which can in particular be the isolated spectral plane when available.

The matrix in reference axes is
$$
 M=R\,U^\dagger\operatorname{diag}(q_1,q_2)U
    =E I-\mathbf P\cdot\boldsymbol\sigma,\qquad
 E=R(q_1+q_2)/2,\quad |\mathbf P|=R(q_2-q_1)/2,\quad m=R\sqrt{q_1q_2}
$$
where the mass formula is used in the positive case. Here $U$ is the unitary coordinate matrix of the reference axes in ordered line bases. The operator itself is scalar on each line and independent of those bases. On the isolated sphere plane, with reference trials $W$ having independent projections, use the isometry $P W(W^\dagger P W)^{-1/2}$ with $P$ the plane projection. This is the comparison convention at both infinities. Unitary changes rotate the components. Lorentz coordinate changes act by determinant-one congruence on $M$. The reference rest space at finite distance is abstract. We assert neither a canonical translation into a tangent space at some distant point nor continuous axes across changes in active blocks. No free time observer enters this convention.

## 3. Well-definedness, sign and zeros

We recall the index argument in enough detail to locate the energy input. The reference squares to $R^2D_S^2+1$. The two operators are self-adjoint elliptic on $H^1$ with compact resolvents, the same leading symbol and infinite spectral tails. Their negative projections (shift cuts slightly left into gaps as necessary) differ compactly by the resolvent identity integrated along a vertical line, since their difference is bounded and the resolvent difference is $O(|\operatorname{Im}z|^{-2})$ there. The index jumps by multiplicity as $t$ increases and labels two finite levels. The residual form has elliptic graph estimate. In particular, since contraction has norm $\sqrt2$,
$$
 s_j(T)\le v_j                                                       \tag{5}
$$
for singular values in increasing order. The pair choices are compact finite-dimensional Stiefel sets. The spin determinant is invariant in unit spin frames, and $|\det\Psi|\le\operatorname{tr}(\Psi^\dagger\Psi)/2$ pointwise gives $0\le d\le1$. Thus $1\le a\le B<\infty$ even at $d=0$. Monotonicity of $H_a$ gives the required order for both inputs of (4).

On a spin filling use $K_{ij}=g(\nabla_i n,e_j)$ in the slice frame and
$\mu=(\operatorname{Scal}+(\operatorname{tr}K)^2-|K|^2)/2$, $j_{\rm mat}=\operatorname{div}(K-\operatorname{tr}K\,g)$, with $\mu\ge|j_{\rm mat}|$. Write $\mathcal D_i=\nabla_i^g+K_{ij}\sigma_j/2$, $D^K=\sum\sigma_i\mathcal D_i$. The spin Gauss formula gives the boundary contraction above. Integration of the real divergence pairing with $\mathcal D_i-\sigma_iD^K$ gives, with ordinary measures,
$$
 \int_S\psi^\dagger(T/R)\psi=
 \int_\Omega\left(|\mathcal D\psi|^2-|D^K\psi|^2+
       \tfrac12\psi^\dagger(\mu I+\sigma(j_{\rm mat}))\psi\right).
$$
The scalar curvature contribution is $\operatorname{Scal}/4$ and the $K$-change of the divergence vector is $(K_{ij}-\operatorname{tr}K\,g_{ij})\psi^\dagger\sigma_j\psi/2$.

For the induced lift, the index of $D^K$ with trace in $P_t$ is $i(t)$ by [P, §3, index lemma](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). The negative tangential symbol supplies the elliptic allowed trace. At the reference deform the bulk zero-order term to zero. The Green pairing with $\Gamma$ vanishes on harmonic traces, whereas $\{\Gamma,RD_S+\Gamma\}=2I$ makes the compression of $\Gamma$ strictly signed on each reference half. The kernel and adjoint kernel have zero trace and equal dimensions. Moving the boundary projection along gap intervals preserves index, and crossing a finite eigenspace adds its dimension. This yields the relative count. At the strict negative cut the identity forces zero trace for a kernel vector, then parallelism and vanishing. Hence $i(0)\le0$.

A boost $f$ induces $G_f=e^{-f\Gamma/2}$ and $G_f^\dagger T_fG_f=T$ by (1) of the observer note, anticommutation and the product rule. The kernel dimension is constant along the path of boosts, so the strict count is also constant. It follows that both signed labels are nonnegative on the induced lift. Such a lift exists since an oriented three-manifold is spin. Every residual is nonnegative. In (4) this gives $q_2\ge q_1=\min(S_1,b_1)\ge0$. In a Minkowski filling two independent constant ambient spinors have traces with $\mathcal A\psi=0$ in the ambient lift, invariant under the change of spin frame. Thus both channels are zero. This argument also covers any DEC filling whose boundary admits the two parallel traces in some lift. No flat holonomy assumption about arbitrary quotients is implicit.

## 4. What fixes the scale and the nonlinear function?

The normalization in [#14319, choice §§1-3](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/choice.md) uses unsigned spin area. In a local determinant-one spin frame the only normalized continuous density invariant under left $SL(2,\mathbb C)$, invariant under common phase and homogeneous of degree two under positive dilations is $|\det\Psi|$. Factor an invertible pair as $\sqrt{\det\Psi}$ times a determinant-one matrix and pass to singular pairs by continuity. Multiplying a quadratic reading by $a$ corresponds to multiplying the pair by $\sqrt a$. We use the largest scale at which every permitted pair has averaged spin area at most one and which obeys the following transport bound.

For a Minkowski parallel plane let $U_0$ be a determinant-one parallel pair, written in the varying observer frame, and $G_0=\langle U_0^\dagger U_0\rangle$. Orthonormalization gives $d=1/\sqrt{\det G_0}$ on this plane. Positive Hermitian matrices of determinant one identify with the future unit hyperboloid, and polarizing the determinant yields
$$
 \det G_0=\left\langle\left\langle -g(n(z),n(w))\right\rangle_z\right\rangle_w
 \le\cosh(D L_*).
$$
Indeed $U_0^\dagger U_0$ represents the observer in a common inertial spin frame up to fixed conventions, and the hyperbolic speed is $|\nabla_v n|$. Integrate on a shortest surface path. In curved geometry there is no common flat identification in general. We **postulate** the same ceiling on the scale. It leaves the flat parallel normalization intact, is finite at zero spin area, and will be tested independently at both ends. These two inequalities and maximality give exactly (3).

Under smooth deformations with a cluster gap outside the selected two slots for every lift, $d$ is locally Lipschitz. In a unitary density identification the determinant modulus integral is preserved and
$|d(\Psi)-d(\Phi)|\le\|\psi_1-\phi_1\|_2+\|\psi_2-\phi_2\|_2$
by multilinearity and Cauchy-Schwarz. Finite contour projections and polar transport are locally Lipschitz by the elliptic graph estimate. The distance and speed bounds vary locally Lipschitzly by metric comparison and taking maxima. The singular-value min-max is locally Lipschitz by the same graph estimate for $\mathcal A$. Thus on the optical chart the ordered outputs and energy are locally Lipschitz there, also at internal degeneracies and at zero $d$. The square root for mass on positive data is continuous. No bound uniform in a closing exterior gap is asserted.

On sphere topology near a bounded compact piece of a spacelike Minkowski graph of the kind in [#14319, Theorem W](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/proof.md), assume the observer chart stays regular along a smooth DEC variation. The isolated doublet initially consists of the parallel traces by the graph lemma there. Thus (3) starts at exactly $\sqrt{\det G_0}$ and varies by $O(t)$ at parameter $t$. Residuals are inactive by (5) and isolation at zero. Changing scale by $O(t)$ acts on levels of order $t$. In the polar axes of that theorem this yields its first response
$$
 M=t B_0^\dagger\left[\frac{1}{8\pi}\int_\Omega
 U_\Omega^\dagger(\dot\mu I+\sigma(\dot j_{\rm mat}))U_\Omega\,dV_0\right]B_0+O(t^2),
 \qquad B_0=(\det G_0)^{1/4}G_0^{-1/2}.
$$
Here $U_\Omega$ denotes the same parallel columns in the filling frame. Differentiating the integrated identity on those columns kills both squares at the initial data. Terms from moving the trial frame pair with the initial zero mode and vanish. This also explains why no derivative of the optical frame enters at first order.

**Round test.** In a symmetry frame take $h=k g_S/R$, $K_T=b g_S/R$, $Z=0$, $s=\sqrt{1+b^2}$, $|k|\le s$. Equations (1)-(2) of the observer note simply change the frame by a constant. We first compute in any symmetry frame. The operator $T=RD_S-k-b\Gamma$ has indexed pair $u_1=u_2=s-k$ by anticommutation and continuation from the unit Dirac pair. Writing $b=\sinh\theta$, the positive branch has columns
$$
 \Psi=(\cosh(\theta/2)I-\sinh(\theta/2)\Gamma)\chi/\sqrt{s}
$$
for the constant Cartesian pair $\chi$ with $RD_S\chi=\chi$. Use $\langle\chi^\dagger\Gamma\chi\rangle=0$. Then $d=1/s$, $D L_*=\pi |b|$, and $\cosh(\pi b)\ge1+b^2$ gives $a=s$. Expanding the derivative and using the spherical Lichnerowicz formula gives
$$
 2R^2{\cal A}^\dagger{\cal A}
 =2(RD_S)^2-I+(k^2+b^2)I-2kRD_S+2kb\Gamma.
$$
On $(RD_S)^2=n^2 I$, $n=1,2,\ldots$, the smaller eigenvalue is $(\sqrt{n^2+b^2}-|k|)^2+n^2-1$. It is minimized at $n=1$ with multiplicity at least two. Hence $v_j=s-|k|$ and
$$
 E=m=R H_s(s-|k|)=R(1-k^2+b^2)/2,\qquad\mathbf P=0 .
$$
Since $k^2-b^2=xy$ is boost invariant, this holds after the optical rule. In spherical symmetry $k=\nu(R)$, $b=n(R)$, giving [the Misner-Sharp expression](https://arxiv.org/pdf/gr-qc/9408002#page=4).

There is a conditional uniqueness statement. Require the response to each capped channel to be a common nondecreasing concave function of the channel at fixed $a$, calibrated in *all* round symmetry frames before imposing the optical choice. Every $a\ge1$, $0\le w\le a$ occurs by taking $b^2=a^2-1$, $k=a-w$. These spheres bound constant-curvature balls of curvature $(1-k^2)/R^2$ (hemisphere when $k=0$) with $K=b g/R$, density $3(1-k^2+b^2)/R^2$ and zero current. On these inputs both signed and residual levels equal $w$, and (4) changes nothing. Hence round matching forces $aw-w^2/2$ there. The left derivative at $a$ vanishes, forcing the constant continuation on $w>a$ by concavity and monotonicity. On negative inputs we adopt the same polynomial as at zero. This last choice is immaterial to DEC positivity. The argument fixes the response under the stated hypotheses. It does not derive all measurement postulates from Einstein's equation.

The remaining parts of the proof are [the uniform transfer and flux computation](limits.md), [the dynamical examples](tests.md) and [the discontinuity theorem](interface.md).
