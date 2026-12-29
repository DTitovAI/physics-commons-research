# Quasi-local four-momentum from the index of the full spinor boundary operator

**Proposed full solution of the construction in [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976).** The [earlier one-component rule, #12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352), needs a strictly positive inward convergence $B$. A two-component observable avoids division by either expansion. Its values change even on the common domain. The [comparison theorem](comparison.md) recovers the earlier rule in a singular limit and explains why a continuous extension preserving all its values is impossible.

**Which prescription is tested here?** Use the residual-bounded rule (5) with the same observer convention and both complete second forms throughout. Its flat test needs no achronality. This choice can assign zero to a curved interior, as shown in §5. The proposal is for the stated existence problem with its listed checks. [Scope and controls](scope.md) trace the four tests. The signed pair before the upper bound supplies the intermediate index theorem and a separate observable. [Trace selection](selection.md) and the [cylinder test](cylinder.md) address a physical comparison within that separate class.

**Summary.** The integral of the Nester–Witten form has two unbounded spectral tails on a closed surface. A reference split of its symbol fixes where to start counting. A boundary index estimate shows that two consecutive levels are nonnegative for every spin filling satisfying the dominant energy constraint. A second count on the complementary side of a flat graph locates the zero modes. This argument uses no sign of the null expansions. Here we first specify a normal observer and the spin structure when the latter is not unique. Sections 1–3 establish the index and sign. Section 4 concerns the signed alternative only. Section 5 defines (5) and the frame, and proves the unrestricted Minkowski test directly. Section 6 proves both four-vector limits. Sections 7–8 examine the strong-field domain, limitations and related work.

## 1. Statement

Use signature $(-+++)$ and geometrized units. A region is a connected smooth compact oriented spacelike spin three-manifold $\Omega$ with smooth closed boundary $S$ in a time-oriented spacetime. Use the spin structure induced from the region. For the flat test use the ambient Minkowski spin structure. Choose an outside, a smooth future unit timelike normal observer $n$ along $S$, and the corresponding outward unit normal $s$ orthogonal to $n$. All spinor norms below use that observer. Put $R^2=|S|/(4\pi)$. We give two prescriptions with the same sign theorem and the same infinity limits.

* The **signed prescription** needs just the intrinsic spin metric, both expansion traces and the normal connection in this frame. It gives zero on the boundary of every compact achronal spacelike domain in Minkowski space. This includes domains in arbitrary smooth spacelike Cauchy slices. No convexity is required.
* The **residual-bounded prescription** uses in addition both second fundamental forms. It gives zero also for arbitrary compact spacelike Minkowski fillings, with no global achronality requirement. It is defined by an explicit upper variational bound in §5. It has weaker rigidity. We give a counterexample to a stronger zero criterion there.

For either rule the matrix is positive semidefinite under the dominant energy constraint on the filling. There is **no sign, nonvanishing or nondegeneracy assumption on either null expansion**. No division by an expansion or inversion of a reference embedding is used. The two rules yield identical four-momenta on all sufficiently large spheres in the two asymptotic regimes of §6, tending to ADM and Bondi–Sachs respectively in the frames specified there. No fill-in must be computed to evaluate them. For several boundary components take the operator on the disjoint union and one common observer convention. The theorem makes no additivity assertion. The scalar readings for a fixed normal observer are $E=R^2(\alpha_1+\alpha_2)/2$ and $m=R^2\sqrt{\alpha_1\alpha_2}$ for the signed prescription under the energy hypothesis. The compression and direction conventions are in §5. Different normal fields can yield different masses, as exhibited in [the comparison with other prescriptions](background.md).

## 2. Surface operator and sign convention

In the filling frame $n$ set $K_{ij}=\langle\nabla_i n,e_j\rangle$, $h_{ab}=\langle\nabla_a s,e_b\rangle$, $H=\operatorname{tr}h$, $A=H+\operatorname{tr}_S K$, $B=H-\operatorname{tr}_S K$, $Z_a=K_{as}$. The surface data have the same meaning in any chosen normal frame. Here $A=\theta_{n+s},\, B=-\theta_{n-s}$. Pauli multiplication is Hermitian with $\sigma_i\sigma_j+\sigma_j\sigma_i=2\delta_{ij}I$. Identify the plus and minus lines by $\Gamma=\sigma_s$. Let $c_a=-\sigma_s\sigma_a$ in a tangent orthonormal frame. Write $D_S=\sum c_a\nabla^S_a$ for the self-adjoint intrinsic Dirac operator, $D_S\Gamma=-\Gamma D_S$. Denote the tangential restriction of the spacetime spin connection by
$$
 \mathcal A_a=\nabla^S_a+\tfrac12 h_{ab}c_b+
       \tfrac12(K_{ab}\sigma_b+Z_a\sigma_s).
$$
With this chirality and sign of $K$ the **full** surface operator is
$$
 F=\sum c_a\mathcal A_a
 =D_S-\tfrac12 H I-\tfrac12(\operatorname{tr}_S K)\Gamma+
       \tfrac12\sigma(Z)
 =\begin{pmatrix}-A/2&T^*\\ T&-B/2\end{pmatrix},
 \qquad T=(D_S+\sigma(Z)/2)|_+ . \tag{1}
$$
It is self-adjoint on $H^1$ in the ordinary $L^2$, with compact resolvent and both spectral tails infinite. The scalar product may equivalently be averaged by $|S|^{-1}$.

For clarity, in the filling let $\mathcal D_i=\nabla_i^g+K_{ij}\sigma_j/2$, $D^K=\sigma_i\mathcal D_i$, $\pi=K-(\operatorname{tr} K)g$, $\mu=(\operatorname{Scal}_g+(\operatorname{tr}K)^2-|K|^2)/2$, $j=\operatorname{div}\pi$. The integrated identity for every smooth spinor is
$$
 \int_S\psi^\dagger F\psi\,dS =
 \int_\Omega\!\left(|\mathcal D\psi|^2-|D^K\psi|^2+
             \tfrac12\psi^\dagger(\mu I+\sigma(j))\psi\right)dV . \tag{2}
$$
Indeed contract $\mathcal D_s-\sigma_sD^K$ on the boundary. The normal derivative drops out and the spin Gauss formula gives (1). In the divergence of $\operatorname{Re}\psi^\dagger(\mathcal D_i-\sigma_iD^K)\psi$, the intrinsic curvature contributes $\operatorname{Scal}_g/4$. The change of the vector field from $K=0$ is $\pi_{ij}\psi^\dagger\sigma_j\psi/2$. Its divergence supplies the derivative of $\pi$ and the cross terms of the squares. The pure $K$ terms of the squares equal $(|K|^2-(\operatorname{tr}K)^2)|\psi|^2/4$. This proves (2), also for $H^1$ by the trace theorem. In particular the boundary form is nonnegative on solutions of $D^K\psi=0$ for $\mu\ge |j|$.

## 3. How to count from the middle of an infinite spectrum

Use the reference $F_* = D_S+R^{-1}\Gamma$. Its square is $D_S^2+R^{-2}$, even when the surface has harmonic spinors. For any real $t$ put
$$
 P_*=\mathbf 1_{(-\infty,0)}(F_*),\quad P_t=\mathbf 1_{(-\infty,t)}(F),\quad
 i(t)=\operatorname{ind}(P_*:\operatorname{ran}P_t\longrightarrow\operatorname{ran}P_*).
 \tag{3}
$$
The map in (3) is the indicated restriction. Equivalently the index is the dimension of $\operatorname{ran}P_t\cap\ker P_*$ minus that of $\ker P_t\cap\operatorname{ran}P_*$. The projections differ by a compact operator. Indeed their order-zero symbols are the same negative projection of the tangential Dirac symbol. One can also move a cut in a gap by the resolvent integral for the sign function. The difference of the two resolvents on the imaginary axis is compact and $O((1+|y|)^{-2})$ in norm away from a bounded interval, since the difference of the operators is bounded. Move cuts off eigenvalues to the left, preserving the strict projection. For the $H^{1/2}$ assertion, take the Sobolev norm at a fixed operator from its spectral scale. Each nearby operator defines a uniformly equivalent norm by its elliptic graph estimate and interpolation. Its own resolvent acts in that norm with the same spectral bound. The resolvent identity then gives the integrable difference estimate in $H^{1/2}$ since the perturbation is smooth multiplication. Each resolvent is compact there by elliptic regularity. We use the relative projection index in $L^2$ and the allowed boundary domains in $H^{1/2}$. The deformation below identifies the counts in these spaces.

Each upward crossing in $t$ adds the multiplicity. Define the ordered signed levels by
$$
 \alpha_j=\inf\{t:i(t)\ge j\},\qquad j=1,2. \tag{4}
$$
These are always finite. They can be followed starting with the first two positive levels of $F_*$ along $F_*+x(F-F_*)$, counting all crossings with multiplicity. Along a deformation use a common gap cut on each sufficiently small parameter interval. Its index is constant there because the projections vary continuously. All levels in any fixed finite window are then ordered by ordinary finite multiplicity. This proves continuity through ties for smooth changes of the lower-order terms. For changes of metric, identify nearby bundles by symmetric orthonormal frame maps with spin lift and use the density correction in §6. Fix a compact affine path as above at the initial metric. Subdivide the path into finitely many closed intervals, each with its own gap cut. Each cut stays in the resolvent along that entire interval for all nearby smooth metrics by the bounded inverse theorem from $H^1$ to $L^2$ and compactness. At a junction the ranks between adjoining cuts are constant by the finite contour projection, as is the rank between zero and the first cut at the invertible reference. Thus the transported labels agree in any common final gap. Ordinary finite-window perturbation gives continuity of the labeled levels, including multiplicities, without assuming a norm estimate for the entire negative projection as the principal symbol changes.

**Index lemma.** In the filling frame $i(t)$ equals the Fredholm index of $D^K$ on $H^1(\Omega)$ with allowed trace $\operatorname{ran}P_t\cap H^{1/2}$ and target $L^2(\Omega)$.

We spell out the elliptic conventions. For inward distance $x$, the leading operator after multiplication on the left by $-\Gamma$ is $\partial_x+D_S$. Indeed the normal derivative in $D^K$ is $-\Gamma\partial_x$ and $-\Gamma\sigma_a=c_a$. The decaying line at a nonzero tangential frequency is the positive eigenspace of the tangential symbol. Thus it is the **negative** spectral space that may be used as the allowed trace. Use the general adapted-operator boundary theory of [Bär–Ballmann, §§4–6, Corollaries 6.1–6.2 and Example 6.3](https://arxiv.org/pdf/1307.3021#page=22). All the manifolds used here are compact. Both $F$ and $F_*$ are self-adjoint adapted operators, since only the principal tangential symbol is prescribed. We need Fredholmness and adjoint regularity. We do not assume that either spectral boundary problem is self-adjoint.

**Direct normalization by the Green pairing.** Keep the allowed negative subspace of $F_*$ fixed and deform $K$ in the interior operator to zero. This adds only bounded multiplication from $H^1$ to $L^2$, compact by Rellich, so the index is unchanged. For $D^0=\sum\sigma_i\nabla_i^g$ the formal adjoint is $-D^0$. Every harmonic trace $\varphi$ has $\int_S\varphi^\dagger\Gamma\varphi=0$ by Green's formula. Put $m_*=R^{-1}$. The anticommutator $\{\Gamma,F_*\}=2m_* I$ implies that the compression of $\Gamma$ to either sign subspace of $F_*$ is diagonal in an orthonormal eigenbasis, with entry $m_*/\lambda$ on an eigenvector of eigenvalue $\lambda$. Indeed $(\lambda+\mu)\langle u_\lambda,\Gamma u_\mu\rangle=2m_*\langle u_\lambda,u_\mu\rangle$, and $\lambda+\mu$ cannot vanish in one sign. The quadratic form is strictly negative on each nonzero negative trace and strictly positive on each nonzero positive trace, with no uniform lower bound needed.

A kernel section with the negative boundary condition therefore has zero trace. For an adjoint kernel section with trace $\varphi$, Green's formula puts $\Gamma\varphi$ in the positive space. It has the same $\Gamma$-quadratic form as $\varphi$ and thus is zero too. Elliptic regularity puts both kernels in the same zero-trace solution space of $D^0$. Conversely any zero-trace solution belongs to both. The index at the reference is zero, without requiring a separate unique continuation assertion.

**Transport of the count.** Move from $F_*$ to $F-tI$ along their affine segment. Use local spectral cuts in gaps. In a common gap the projections vary continuously in both $L^2$ and $H^{1/2}$ norm by the integrable resolvent difference estimate above. The trace map $\mathfrak t$ has a bounded right inverse $J$. For nearby projections $P,Q$, $S=QP+(I-Q)(I-P)$ intertwines them and is close to the identity on $H^{1/2}$. The invertible map $I+J(S-I)\mathfrak t$ realizes the same change on traces and is the identity on the zero-trace subspace. Thus nearby allowed projections identify the boundary domains continuously in $H^1$ and the Fredholm index is constant. At a change of cut, the allowed space gains or loses exactly the finitely many intervening eigenspaces. Surjectivity of the trace gives exactly the signed dimensional change in the Fredholm index, as also follows from Corollary 6.2. The relative index (3) has the same changes by restriction or enlargement of its domain. Finite common-gap neighborhoods cover the segment. At an endpoint eigenvalue take a gap immediately below it to implement strict inequality. Both counts agree, proving the lemma.

**Second normalization check.** The negative space of $F_*$ is a graph over the minus line with graph operator
$$
 -D_S^-\big(\sqrt{D_S^+D_S^-+R^{-2}}+R^{-1}\big)^{-1},
$$
where $D_S^-$ maps minus to plus. This follows from the two-by-two block diagonalization and is zero on harmonic minus sections. Multiplying this graph operator by a number in $[0,1]$ keeps the order-zero graph condition elliptic, because its principal line is complementary to the decaying line of opposite graph sign. At zero it permits all minus traces. For $K=0$ the parallel quaternionic structure $i\sigma_2$ followed by conjugation interchanges that kernel and the adjoint kernel with plus traces. This recovers the same zero index independently of the sign-compression computation.

**Positivity.** At the cut $t=0$, (2) forbids a nonzero negative trace of a harmonic spinor under the energy constraint. A zero trace forces $\mathcal D\psi=0$ and hence $\psi=0$. Thus $i(0)\le0$ and $\alpha_2\ge\alpha_1\ge0$. With strict constraint somewhere, even allowing the full zero eigenspace leaves no kernel, so both selected levels are strictly positive. More generally, if $k$ selected levels vanish, the nonpositive trace condition has index at least $k$. Its kernel provides at least $k$ independent parallel spinors by (2).

An observer boost with rapidity $f$ sends $(A,B,Z)$ to $(e^f A,e^{-f}B,Z+df)$. Transport $(u,v)$ by $G_f=\operatorname{diag}(e^{-f/2},e^{f/2})$. In (1) the gradient terms cancel and $G_f^\dagger F'G_f=F$ as forms. The kernel dimension is constant along $xf$ and local spectral separation from the rest of the spectrum prevents any additional zero crossing. Consequently both indices at the sides of zero are unchanged. All sign and zero-count assertions hold for every smooth normal observer. The positive numerical values may depend on the observer.

## 4. Flat normalization for the signed prescription

Kernel dimension alone would be insufficient. The zero eigenspace could a priori lie below the index cut. For a connected boundary of an acausal domain we prove that the cut is exactly at its start. The vanishing conclusion extends to achronal domains by continuity.

Let the compact domain be acausal in Minkowski space. Its spatial projection is a local diffeomorphism, one-to-one by acausality, with smooth image a compact domain $U$. The height $f$ satisfies a uniform Lipschitz bound strictly below one on $U$ in Euclidean distance. Indeed off a neighborhood of the diagonal use compactness and strict spacelike separation, and near the diagonal use the smooth spacelike graph charts extended a little across the boundary. The same bound, with a slightly larger constant still below one, holds on a small closed neighborhood for a smooth extension, by the same compactness argument.

We may continue the graph smoothly to one constant outside a large ball while keeping $|\nabla f|<1$. Prescribe zero sufficiently far away in addition to the extended data, choose a common Lipschitz constant $L<1$, and extend by the infimum of the cones $f(y)+L|x-y|$. Mollification preserves that bound. Glue to the exact graph by a fixed cutoff in the smooth overlap, where mollification converges in $C^1$. The result remains spacelike. Periodize in a sufficiently large spatial cube and take the quotient to give a compact spacelike torus in a flat spacetime. Choose a spin structure antiperiodic along one generator. On the original ball it agrees with the Minkowski structure.

Apply the index lemma on the complementary part with allowed **nonpositive** boundary spectrum. Its outward conormal is reversed, and in the same ambient spinor identification $F_{\rm ext}=-F$ and $F_{*,{\rm ext}}=-F_*$. Its allowed projection is $I-P_0$ and its reference is $I-P_*$. Complementary projection pairs have opposite indices by the two intersection formula in §3. Thus the exterior index is $-i(0)$. The nonpositive exterior cut here can be implemented by a gap just above zero. To see the signs, keep the same spinors and the same future time normal. Reversing $s$ reverses $\Gamma$ and both tangential Clifford coefficients. The spacetime tangential derivative stays fixed, so $F$ reverses as well. By (2) every exterior kernel element must be spacetime-parallel. On the component meeting the outside of the central ball the antiperiodic loop precludes such spinors. On each other component the complex dimension is at most two.

If the boundary has $b$ connected components, the complement has at most $b$ components since each meets a whole boundary component. Consequently
$$
 -2(b-1)\le i(0)\le0 .
$$
Meanwhile **each** boundary component has two independent zero modes from the restrictions of the local constant ambient spinors, extended by zero on the other components. Thus $i(0)+\dim\ker F\ge2$. The selected $\alpha_1,\alpha_2$ both vanish. In particular $i(0)=0$ for connected $S$. The boost argument transfers this assertion to every smooth normal observer. For an achronal spacelike domain allowing null-separated pairs, spatial projection is still injective. Scaling the height by $1-\varepsilon$ gives acausal graphs and continuity gives the same conclusion.

There is also a direct check on the exterior sign in §4. Cut the compact graph over the torus along $S$. For the full closed operator the index is zero by bounded perturbation of the skew-adjoint intrinsic operator. The [splitting theorem of Bär–Ballmann, Theorem 6.5](https://arxiv.org/pdf/1307.3021#page=22) gives this same index as the sum with boundary conditions $F<0$ on the inside and $F\ge0$ in the same identification on the outside. In particular zero must be assigned to only one side.

## 5. Matrix, the upper bound in (5), and an adverse example

For the signed prescription set $e_j=\alpha_j$. For the residual-bounded prescription use
$$
 d_j^2=\inf_{\dim W=j}\ \sup_{0\ne\psi\in W}
 \frac{\int_S \sum_{a=1}^2 |\mathcal A_a\psi|^2}{\int_S|\psi|^2},
 \qquad e_j=\min\{\alpha_j,\sqrt2\,d_j\}. \tag{5}
$$
Test subspaces are complex subspaces of $H^1$. This is the largest pair at or below the signed levels subject to the upper test that $j$ almost-parallel boundary sections bound the $j$-th reading by their contraction error. The dimension factor is from $|F\psi|^2\le 2\sum|\mathcal A_a\psi|^2$. Thus the $j$-th smallest singular value of $F$ is at most $\sqrt2\,d_j$. This variant preserves the sign conclusion by §3, including the possibility of a negative reading without the energy hypothesis. In Minkowski space two constant spinors imply $d_1=d_2=0$ irrespective of global causality and topology. When the two indexed levels are the two levels nearest zero in modulus, the upper test is inactive, even if their order by modulus is reversed. The smaller singular value dominates $\alpha_1$ if $\alpha_1\ge0$, and the larger dominates $\alpha_2$ if $\alpha_2\ge0$.

Let $V$ be the span of two orthonormal eigenvectors at the indexed slots of $F$, choosing a subspace inside any tie across an endpoint as part of the frame data. For (5) assign the ordered $e_j$ in the ordered eigenbasis, specifying the basis within a tie if needed. Write $Q$ for the resulting operator on $V$. For an isometry $J:\mathbb C^2\to V$ with the area-average norm define
$$
 M=R^2 J^\dagger QJ=E I-\mathbf P\cdot\sigma,\qquad
 E=\tfrac12 R^2(e_1+e_2),\quad |\mathbf P|=\tfrac12 R^2(e_2-e_1),\quad
 m=R^2\sqrt{e_1e_2}
$$
in the positive case. Spatial axes rotate by unitary conjugation. External Lorentz frames act by $M\mapsto G^\dagger M G$ for $G\in SL(2,\mathbb C)$. Changing the normal observer field in the construction is a different choice of measurement data. No observer-independent claim for the numerical eigenvalues under that change is made. For two calibration trials $U$ use $J=P_V U(U^\dagger P_V U)^{-1/2}$ when the projection has rank two. Otherwise choose an orthonormal basis as frame data. Scalars are continuous through ties. A preferred transport of axes through a crossing with an unselected level is not asserted.

**Countertest.** On a time-symmetric round boundary with $h=\kappa g_S$, $F=D_S-\kappa$. Its signed levels are both $1/R-\kappa$. Indeed move from $F_*$ first to $D_S$ (there is no intrinsic zero on the sphere) and then translate all levels. In a ball $g=dt^2+r(t)^2d\omega^2$, choose smooth $r'$ nonincreasing from $+1$ near the center to $-1$ before the boundary, stopping with $r=R>0$. Then
$$
 \operatorname{Scal}=2(1-(r')^2)/r^2-4r''/r
$$
is nonnegative and strictly positive somewhere. The outer boundary has $\kappa=-1/R$. The signed energy is $2R$. Yet the flat exterior collar in reversed radial coordinates carries two ambient parallel traces, and (5) gives zero. This disproves strict rigidity for (5). The signed alternative distinguishes this interior from an ordinary flat ball. Even on positive-curvature round data the signed rule gives the Brown–York value $R(1-R\kappa)$ in the time-symmetric convex round case. It does not retain the Misner–Sharp equality of #12352 in general.

**Boundary of the statement.** The signed formula applies to all the indicated spin fillings for positivity under the energy constraint. Its flat assertion above uses an achronal Minkowski region. Formula (5) is the version with the unrestricted flat assertion and only the stated nonnegative-mass test.

## 6. The two four-vector limits

Use $\gamma=g_S/R^2$ and the normalized operator $\mathcal F=RF$. On the round model $\mathcal F_0=D_\omega-I$ with the intrinsic Dirac spectrum $\pm k$ of multiplicity $2k$, $k=1,2,\ldots$. This spectrum follows from $D_\omega=\sigma\cdot\mathcal L+I$ in a Cartesian trivialization, $(\sigma\cdot\mathcal L)^2=\mathcal L^2-\sigma\cdot\mathcal L$, and the trace on each harmonic degree. The zero pair is the constant Cartesian pair. It is the indexed pair by the translation argument in §5. The remaining spectrum has distance at least one from zero.

Identify nearby spinors by the symmetric orthonormal frame identification with spin lift and the square root of the area-density ratio. If $\gamma-\omega=O(\epsilon)$ in $C^1$, $RA/2-1,RB/2-1,Z=O(\epsilon)$ in angular uniform norm, then $\mathcal F-\mathcal F_0=O(\epsilon):H^1\to L^2$. The resolvent identity on the circle of radius $1/2$ gives a rank-two cluster and an $O(\epsilon)$ change in its projection from $L^2$ to $H^1$. No other level can be closer to zero for sufficiently small errors. The index labels agree by continuity, and (5) is inactive. For trial spinors $U\chi$ within $O(\epsilon)|\chi|$ in $H^1$ of the Cartesian pair and the polar frame of §5,
$$
 \chi^\dagger M\chi=\frac{1}{4\pi}\int_S (U\chi)^\dagger F(U\chi)\,dS
       +O(R\epsilon^2)|\chi|^2. \tag{6}
$$
Indeed the discarded projection has $H^1$ norm $O(\epsilon)$ and is spectrally orthogonal to the retained part. The polar Gram correction is $O(\epsilon)$ acting on a form of size $O(\epsilon)$ in normalized units. The factor $R^2/|S|=1/(4\pi)$ fixes the normalization. No division by the splitting within the pair occurs.

At spatial infinity take spheres of coordinate radius $r$, $g_{ij}=\delta_{ij}+d_{ij}$ with $d=O_2(r^{-1})$, $K=O_1(r^{-2})$ and assume convergence of the ADM fluxes. Each controlled derivative gains one inverse power of $r$. Take the slice observer and constant spin components $\chi$ in the symmetric Cartesian orthonormal frame. Then $\epsilon=1/r$, $R=r+O(1)$, and the hypotheses of (6) follow by differentiating the induced metric and normal. Write $\xi_i=\chi^\dagger\sigma_i\chi$. The spin connection change is $-\omega_{ij}(e_a)\sigma_i\sigma_j/4$ with $\omega_{ij}(e_a)=(\partial_i d_{aj}-\partial_j d_{ai})/2+O(r^{-3})$. Contract with $-\sigma_s\sigma_a$ and use the real scalar part $\delta_{ka}\delta_{ij}-\delta_{ki}\delta_{aj}+\delta_{kj}\delta_{ai}$ of $\sigma_k\sigma_a\sigma_i\sigma_j$. With Euclidean normal $\nu$ this gives the integrand
$$
 \tfrac14(\partial_i d_{ij}-\partial_j d_{ii})\nu^j|\chi|^2+
 \tfrac12\pi_{ij}\nu^i\xi_j+O(r^{-3}).
$$
The area replacement costs $O(1/r)$ after integration. Thus the limit is $E_{\rm ADM}I-\mathbf P_{\rm ADM}\cdot\sigma$, with $(P_{\rm ADM})_j=-\lim\int\pi_{ij}\nu^i\,dS_0/(8\pi)$ for this sign of $K$.

At null infinity use the [Chen–Wang–Yau metric (1.1)](https://arxiv.org/pdf/1002.0927)
$$
 -UV\,du^2-2U\,du\,dr+g_{ab}(dx^a+W^a du)(dx^b+W^b du).
$$
Along a smooth cut $u=u_0$ use the Bondi area gauge $\det g=r^4\det\omega$ in a neighborhood, $r^{-2}g=\omega+C/r+O(r^{-2})$, $U=1+O(r^{-2})$, $V=1-2m/r+O(r^{-2})$, $W=w/r^2+O(r^{-3})$, including two angular derivatives and one scaled radial derivative. Set $\ell=\partial_r$, $k=2(\partial_u-W^a\partial_a-(V/2)\partial_r)/U$ and $n=(\ell+k)/2$. The area derivative and the mixed connection give
$$
 A=2/r,\quad B=2(V/r+\operatorname{div}_\omega W)/U,\quad
 Z_a=(\partial_a U-g_{ab}\partial_r W^b)/(2U).
$$
Hence $R=r$, $RA/2=1$, $RB/2=1+(-2m+\operatorname{div}w)/r+O(r^{-2})$, $Z=w^\flat/r+O(r^{-2})$. No control of the size of the news beyond these hypotheses is used. Transport the Cartesian pair by the angular symmetric frame map. Its angular Dirac first variation has zero real expectation. The frame variation contracts $-C_{ab}c_a\nabla^\omega_b\chi/(2r)$, which vanishes by $\nabla^\omega_b\chi=-c_b\chi/2$ and $\operatorname{tr}C=0$. Connection variations are real multiples of $c_a c_1c_2$, skew Hermitian. There is no area variation. Put $p=x\cdot\xi$ on the unit sphere, so $|\Pi_-\chi|^2=(|\chi|^2-p)/2$. Formula (6) gives
$$
 \chi^\dagger M\chi =
 \frac1{4\pi}\int\left[(2m-\operatorname{div}w)(|\chi|^2-p)/2
                 +w\cdot\nabla p/2\right]d\omega+O(r^{-1})|\chi|^2.
$$
The two shift terms cancel by integration by parts, since $\nabla(|\chi|^2-p)=-\nabla p$. Polarization gives the limit $\int m(I-x\cdot\sigma)d\omega/(4\pi)$, the Bondi–Sachs four-vector in that cut frame. This also tests the dipole.

A local check also follows. On small spatial geodesic spheres with $K(p)=0$ the angular errors are $O(r^2)$, giving an $O(r^5)$ error in (6). Apply (2) to constant normal-frame components, for which the squared derivative terms are $O(r^2)$. The linear term of the curvature density integrates to zero at leading order. Thus $M=r^3(\mu I+\sigma(j))/6+O(r^5)$, with the expansion-positive convention for $K$.

## 7. Actual failures of the holomorphic selection

The uncharged holomorphic propagation equations in [Reall, (28)–(29)](https://arxiv.org/pdf/2410.11956#page=13) are triangular when the outgoing shear vanishes. If the inward expansion also vanishes, both components separately obey chiral Cauchy–Riemann equations in the normal and intrinsic spin connection. The usual two-spinor construction needs two solutions independent at each point. The tests below concern the existence of the required frame.

**A spherical failure with both expansions zero.** Take a hemisphere of the spatial three-sphere in
$$
 -d\tau^2+L(\tau)^2(d\chi^2+\sin^2\chi\,d\omega^2),\qquad L(\tau)=L_0\cos(\tau/L_0)
$$
near zero. At zero $8\pi\rho=3/L_0^2$, $8\pi p=1/L_0^2$ by the warped product curvature, hence the dominant energy condition is strict on a time neighborhood. On the equator at zero both second forms and $Z$ vanish. The two spin line bundles have degrees $1,-1$ in some order. The chiral holomorphic condition on the negative-degree line has only the zero solution on the sphere, so a pointwise spin frame cannot be formed. The reverse chirality has the same obstruction. In contrast $F=D_S$, and both signed levels are $1/L_0$, giving $M=L_0 I$. During evolution on the same equator they are $\sqrt{L^{-2}+(\dot L/L)^2}$, from the two-by-two Dirac blocks. The assignment passes through zero expansion without a singularity. At time zero a small normal deformation by a degree-two harmonic $Y$ has
$$
 \delta H=-(\Delta+2/L_0^2)Y=4Y/L_0^2.
$$
Both $A$ and $B$ change sign on the **same** deformed sphere. The original #12352 rule cannot be used in either time orientation there. The sign follows for the signed rule from §3 and for (5) from §5. The [strong-field checks](scope.md) show why (5) retains the stated values on both the undeformed equator and the evolving torus. We do not assert holomorphic failure for every deformation.

**An open family with no holomorphic solution.** Take a solid torus, $0\le t\le t_0$, $x_0=\cos t_0=1/5$, both angles of period $2\pi$, and
$$
 g_0=L^2(dt^2+\sin^2t\,d\theta^2)+b^2 e^{2\delta(1-\cos t)}d\phi^2,
 \qquad \delta=5/24,\quad b>0 .
$$
The warp is smooth at the disk axis. Write $p=L\sin t_0$, $q=b e^{\delta(1-x_0)}$, $c=\cot(t_0)/L=\delta\sin(t_0)/L$. The boundary principal curvatures are both $c$. In the spacetime $-d\tau^2+s(\tau)^2 g_0$ take $s=1-c\tau-\delta\tau^2/(2L^2)$ near zero. Put $a=-\dot s/s$. Then $K=-ag$, $Z=0$, $A=2(c/s-a)$, $B=2(c/s+a)$. The outgoing expansion passes through zero at $\tau=0$. Both null shears vanish.

For verification, the three sectional curvatures of $g_0$, in order $t\theta,\theta\phi,t\phi$, multiplied by $L^2$, are $1,-\delta\cos t,-\delta\cos t-\delta^2\sin^2t$. Denote their dimensional sum by $C$ and the curvature opposite direction $i$ by $K_i$. Warped product contraction gives $8\pi\rho=3a^2+C/s^2$, $8\pi p_i=-2\ddot s/s-a^2-K_i/s^2$, with no momentum flux. At zero $c^2L^2=1/24$. The bounds on $8\pi L^2(\rho+p_i)$ and $8\pi L^2(\rho-p_i)$ from below are respectively $2/24-\delta^2$ and $4/24+1-5\delta-\delta^2$, both strictly positive. Compactness gives the full energy condition on a uniform time neighborhood.

The induced spin structure is antiperiodic around the disk meridian in the product boundary frame. Choose periodic spinors along $\phi$. In the flat boundary frame either chiral Cauchy–Riemann operator has nonzero symbol at every allowed Fourier frequency. In (29b) the shear term vanishes, so that component is zero. Equation (29a) then forces the other to vanish. The other chirality has the same property. This is an explicit test of the equations beyond the customary spherical setting. The triangular operator has bounded inverse $L^2\to H^1$ on the spin pair, by its Fourier blocks. Small smooth perturbations preserve invertibility by the Neumann series after bundle identification. In addition a smooth flat compact torus has no Euclidean three-space isometric immersion. At a farthest point from a fixed center the second derivative of squared distance forces both principal curvatures to have the same strict sign, contradicting flatness.

For these data the full operator is $D_S+a\Gamma-c/s$. For each frequency
$$
 \nu_{mn}^2=s^{-2}\big((m+1/2)^2/p^2+n^2/q^2\big),\qquad
 \operatorname{spec}_{mn} F=-c/s\ \pm\sqrt{\nu_{mn}^2+a^2}.
$$
The lowest positive branch occurs twice, separated from the next one. The index starts at that branch by shifting the diagonal mass and scalar terms from the reference. Its value is $\sqrt{1/(4p^2s^2)+a^2}-c/s>0$ since $cp=1/5$. There is no mean curvature gauge requirement. With $q=L$ a normal displacement $\cos(2\phi)$ at time zero changes $A$ to first order by $3\cos(2\phi)/L^2$, since $|h|^2+\operatorname{Ric}_{g_0}(\nu,\nu)=1/L^2$ with $\nu$ the unit spatial conormal. Thus holomorphic failure persists on an open set where $A$ changes sign and $B>0$. This toroidal comparison also applies to the old #12352 prescription on its strict domain.

## 8. What distinguishes the rule

[G. Bergqvist, CQG 9 (1992) 1917](https://doi.org/10.1088/0264-9381/9/8/012) already describes many positive mass constructions with flat and asymptotic checks. The accessible abstract does not establish whether that family contains the present index prescription. [Reall, §3](https://arxiv.org/pdf/2410.11956#page=13) and the earlier [Dougan–Mason construction](https://doi.org/10.1103/PhysRevLett.67.2119) supply essential background. Neither the boundary identity nor the listed physical checks alone establish priority. A closer precedent for the sign argument is [Rigidity of spin fill-ins, Lemma 3.1](https://arxiv.org/pdf/2404.17533#page=7) which uses an APS cut of a boundary Dirac operator shifted by a nonnegative comparison function. The proposed observable uses two levels labeled by the index, both traces of extrinsic curvature, and the normal connection without that sign condition. Compare also [Raulot on spin fill-ins](https://arxiv.org/abs/2609.08720) and [the recent spin rigidity study](https://arxiv.org/abs/2612.15231). Their stated comparisons concern geometric inequalities and Liu–Yau or Wang–Yau energies. A complete priority comparison is outstanding.

Here no scalar expansion weight is needed. In the chosen observer norm the order-one principal symbol has speeds $+1,-1$ for every unit covector. Among pointwise positive Hermitian weights $W$ on the full spin bundle, requiring **those same two speeds** implies $\det W=1$ by taking determinants and $\operatorname{tr}(W^{-1}i c(\xi))=0$ for every tangent $\xi$ by taking traces. Hence $W$ is diagonal in the grading with reciprocal entries, precisely the remaining normal boost freedom. Fixing the observer so that the two lines have the same norm gives $W=I$. Uniqueness here is relative to this local symbol condition and observer.

At fixed principal symbol the cut in (3) is normalized by the zero-index local chiral problem and transported by finite multiplicity jumps. The two slots are the first two guaranteed nonnegative by the index inequality. A shift downward encounters strictly negative levels on the Euclidean sphere. A shift upward loses the flat two-plane on that sphere. This singles out this choice among consecutive, fixed-index pairs. The norm is tied to the normal observer. The [bounded-boost theorem](calibration.md) quantifies this dependence, and [the observer calculation](selection.md) selects data for the signed rule. It does not give a canonical comparison of different surfaces, monotonicity, or a resolution of all stronger versions of the quasi-local mass problem.

See [the comparison with previous spinor choices](background.md) for an explicit change-of-observer example, and [the spectral limit and discontinuity theorem](comparison.md) for the precise relation to #12352.
