# The filling question for a two-level spinor measurement

A partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976), extending [#13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531). Denote the [pinned two-component construction](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md) by [P]. Equation (5) below is its residual-bounded prescription. This paper gives the precise dependence on a filling, an alternative when only the ordinary geometry is supplied, a stability selection theorem and an obstruction to observer minimization. The fixed-lift measurement of [P] stays unchanged.

## 1. Input, operator and counting convention

Use smooth data on a compact closed oriented spacelike surface $S$ with outside and time orientation, a future unit normal observer $n$ and the corresponding outward spacelike normal $s$. A filling, when invoked, is a connected compact oriented spin spacelike three-manifold with this boundary in a four-dimensional time-oriented spacetime. We first record the surface spin structure $\sigma$ induced using the oriented normal frame. A boost of that frame is homotopic to the identity. Normal fields specifying measurements are fixed when comparing fillings, even if the unit normals of the two slices differ.

With signature $(-+++)$ set
$$
 R^2=|S|/(4\pi),\quad h_{ab}=\langle\nabla_a s,e_b\rangle,\quad
 K_{ab}=\langle\nabla_a n,e_b\rangle,\quad Z_a=\langle\nabla_a n,s\rangle,\quad
 A=\operatorname{tr}(h+K),\quad B=\operatorname{tr}(h-K).
$$
Use Hermitian Pauli matrices $\sigma_i$, $\Gamma=\sigma_s$, $c_a=-\Gamma\sigma_a$, the intrinsic spin connection $\nabla^S$, and $D=\sum c_a\nabla^S_a$. Each lift supplies
$$
 \mathcal A_a=\nabla^S_a+\tfrac12 h_{ab}c_b+
       \tfrac12(K_{ab}\sigma_b+Z_a\Gamma),\qquad
 F=C\mathcal A=\sum c_a\mathcal A_a
  =\begin{pmatrix}-A/2&T^*\\ T&-B/2\end{pmatrix},\qquad
 T=(D+\sigma(Z)/2)|_+ .
$$
In particular $F$ is self-adjoint with domain $H^1$ and compact resolvent. The $L^2$ product can be area averaged. Let $P_*$ be the negative projection of $D+R^{-1}\Gamma$, which is invertible by squaring. With $P_t=1_{(-\infty,t)}(F)$ set
$$
 i(t)=\operatorname{ind}(P_*:\operatorname{ran}P_t\longrightarrow\operatorname{ran}P_*),
 \qquad\alpha_j=\inf\{t:i(t)\ge j\},\qquad j=1,2 .
$$
The projection difference is compact. For example move cuts off eigenvalues preserving the indicated projections and integrate the difference of resolvents on the imaginary axis. The resolvents are compact, their difference is $O((1+|y|)^{-2})$ by the bounded difference of the operators, and the cuts are in gaps. The integer jumps by the multiplicity as eigenvalues are added. It fixes the labels in a two-sided infinite spectrum. Write
$$
 d_j=\min_{\dim W=j,\ W\subset H^1}\ 
       \max_{0\ne\psi\in W}\frac{\|\mathcal A\psi\|}{\|\psi\|},
 \qquad e_j^\sigma=\min\{\alpha_j^\sigma,\sqrt2\,d_j^\sigma\}.           \tag{5}
$$
Equivalently $d_j^2$ are the two lowest eigenvalues of the closed derivative form. The superscript labels the corresponding lift on all these objects.

**Fixed lift.** For two fillings inducing the same spin structure under the specified boundary identification and the same metric, forms, connection and normal frame, all displayed operators are unitarily identified by the boundary spin isometry. It intertwines the reference and cut projections, the restricted Fredholm maps and the two derivative forms. Hence both $e_j^\sigma$ agree, including at ties. With the same axes and calibration choices the matrices of [P] agree as well. This is equality of boundary evaluations. No field equation on the interior or equality of the two bulk spin structures is required for that equality.

## 2. Exactly where a filling enters the sign proof

For clarity here is the index argument from [P, §§2–3] used in our extension. In the slice frame take $K_{ij}=\langle\nabla_i n,e_j\rangle$ in the bulk, $\pi=K-(\operatorname{tr}K)g$, $\mu=(\operatorname{Scal}_g+(\operatorname{tr}K)^2-|K|^2)/2$ and $j_{\rm bulk}=\operatorname{div}\pi$. If $\mu\ge|j_{\rm bulk}|$, then for the induced lift $\alpha_2\ge\alpha_1\ge0$. If the inequality is strict somewhere then $\alpha_1>0$.

Indeed for $\mathcal D_i=\nabla_i^g+K_{ij}\sigma_j/2$ and $D^K=\sum\sigma_i\mathcal D_i$ the integrated identity is
$$
 \int_S\psi^\dagger F\psi=
 \int_\Omega\left(|\mathcal D\psi|^2-|D^K\psi|^2+
       \tfrac12\psi^\dagger(\mu I+\sigma(j_{\rm bulk}))\psi\right).
$$
Contract the outward component of $\operatorname{Re}\psi^\dagger(\mathcal D_i-\sigma_iD^K)\psi$ and use the spin Gauss identity above. The divergence at $K=0$ gives the two derivative squares and $\operatorname{Scal}_g/4$ by the spin curvature contraction. The vector correction is $\pi_{ij}\psi^\dagger\sigma_j\psi/2$. Differentiation gives the momentum term and the cross terms, while the pure $K$ terms of the two squares sum to $(|K|^2-(\operatorname{tr}K)^2)|\psi|^2/4$.

Allow negative boundary traces for $F$ on $D^K$. The inward principal operator after multiplication by $-\Gamma$ is $\partial_x+D$, so the allowed negative subspace is the elliptic choice. We use [Bär and Ballmann, Corollaries 6.1–6.2](https://arxiv.org/pdf/1307.3021#page=22) for Fredholmness, regularity and finite changes of the boundary condition. Here are details identifying its index with $i(0)$.

* At the reference negative condition deform $D^K$ to $D^0$ by a compact zeroth order perturbation $H^1\to L^2$. Green's formula gives zero integrated $\Gamma$-form on every $D^0$-harmonic trace. On either sign subspace of $F_*=D+R^{-1}\Gamma$ this form has strict sign since in its eigenbasis $(\lambda+\nu)\langle u_\lambda,\Gamma u_\nu\rangle=2R^{-1}\langle u_\lambda,u_\nu\rangle$. For the adjoint condition $\Gamma$ times the trace is in the positive subspace and has the same $\Gamma$-form. Kernel and adjoint kernel thus have the same zero-trace solutions and the reference index is zero.
* Along the affine path from $F_*$ to $F$, use local cuts in gaps. The projections vary continuously also on $H^{1/2}$ by the same resolvent estimate in uniformly equivalent spectral graph scales and interpolation. Nearby projections $P,Q$ are intertwined by $V=QP+(1-Q)(1-P)$. A bounded right inverse $J$ of the trace $\tau$ lifts this change by $I+J(V-I)\tau$ between the two $H^1$ domains. The Fredholm index is locally constant. Moving a cut adds the same signed finite rank to both indices, since the trace is onto. At a zero eigenvalue use a gap just below zero for the strict cut.
* The identity above excludes nonzero negative traces of $D^K$ solutions. Zero trace forces a parallel solution and then zero. Thus $i(0)\le0$. With strict inequality in the bulk somewhere, even a nonpositive boundary trace forces a zero solution by parallelism, so $i(0+)\le0$. These are the stated signs.

An arbitrary smooth normal boost sends $(A,B,Z)$ to $(e^f A,e^{-f}B,Z+df)$. With $G_f=\exp(-f\Gamma/2)$ one has $G_f^\dagger F_f G_f=F$. The congruence preserves kernel dimension along the boost path. Gaps on either side ensure that both counts at zero stay fixed, giving the same sign conclusion for the prescribed observer. A spin structure that fails to extend over this filling is given **no** sign guarantee by this argument.

## 3. Eliminating the discrete input

Let $\mathcal B$ contain all spin structures on the oriented boundary whose total Arf invariant is zero. On a disjoint union use the sum modulo two. These are exactly the topologically spin-bounding structures by [Debray and Gunningham, Theorems 3.2, 3.6 and Example 3.8](https://adebray.github.io/papers/arf_brown.pdf#page=6). No extension over a prescribed metric or filling is tested. In a symplectic basis the invariant is $\sum_i q(a_i)q(b_i)$ modulo two for the quadratic refinement $q$. For a connected genus $g$ surface there are $(4^g+2^g)/2$ even choices, since in each pair three choices have positive parity sign and one has negative parity sign. Every actual spin filling contributes a member. A sphere has only one.

**Theorem U.** With the same geometric data and no lift selection, set
$$
 e_j^\circ=\min\left\{\max_{\sigma\in\mathcal B}\alpha_j^\sigma,
                   \sqrt2\min_{\tau\in\mathcal B}d_j^\tau\right\}.
                                                                    \tag{U}
$$
For an ordered pair $e_1\le e_2$ put
$$
 M=R^2 V^\dagger\operatorname{diag}(e_1,e_2)V=E I-\mathbf P\cdot\boldsymbol\sigma,
 \quad E=R^2(e_1+e_2)/2,\quad |\mathbf P|=R^2(e_2-e_1)/2,\quad
 m=R^2\sqrt{e_1e_2}
$$
where the last expression is used on nonnegative data. $V$ specifies reference axes. On spheres use precisely the calibration of [P, §5] recalled below. When several lifts are present, use a supplied ordered pair of axes in the two-dimensional reference spin space, or equivalently specify the direction of $\mathbf P$ in the observer's rest space if it is nonzero. One can use the third axis of a supplied spatial triad by taking $V=I$. This convention gives invariant scalar readings and a reference-dependent direction. No preferred direction on a higher-genus surface follows from (U). There is no identification of eigenspaces on distinct spin bundles.

The two readings are ordered. They depend only on the surface data up to oriented isometry since relabelling the finite family permutes the inputs to the two extrema. They lie between the minimum and maximum of (5) over the lifts **slot by slot**. The lower bound follows by lowering the maximum of the signed entries to their minimum. The upper bound follows by taking a lift maximizing the signed entry and using its own derivative bound. A single lift need not attain (U). The choice of extrema is characterized by the explicit stability requirements of [Theorem S](selection.md).

With one dominant-energy filling, its lift witnesses a nonnegative signed maximum. Every residual bound is nonnegative. This proves the future causal or zero conclusion without requiring all lifts to extend over that filling. For a compact spacelike Minkowski region the ambient parallel pair gives $d_1=d_2=0$ on its induced lift, forcing (U) to vanish. Neither argument imposes a sign on a null expansion. The two uses of a lift need not select the same extremizer. The scalar readings are continuous under smooth data changes on a fixed surface, using the finite family, the form comparison for $d_j$ and the local-gap labeling for $\alpha_j$ in [P, §3]. For metric changes one can cover the path from reference to final operator by finitely many intervals with gap cuts. These cuts persist under small $H^1\to L^2$ changes. The finite ranks between adjacent cuts at their junctions stay constant by resolvent contours.

On a connected boundary with one filling strict somewhere, (U) gives **zero energy** exactly when at least one bounding lift admits two independent $\mathcal A$-parallel spinors. Indeed the maximum signed entry in slot 2 is strictly positive. Two such spinors are a frame by uniqueness of parallel transport. Equivalently the tangential Lorentz connection has trivial holonomy and its parallel frame induces a bounding spin structure. To see the discrete qualification, when Lorentz holonomy is trivial the spin holonomies are central signs. These define a character of $\pi_1(S)$, and changing the spin lift by that character kills it uniquely. This does not imply a flat interior. Zero mass alone requires only one zero slot.

## 4. Two fillings with an identical spacetime collar

Take the boundary torus with angles of period $2\pi$ and intrinsic metric $a^2d\theta^2+b^2d\phi^2$ at time zero. We first fill the $\theta$ circle by a disk with metric $dr^2+w_a(r)^2 d\theta^2$. Choose a smooth nonincreasing function $\beta$ equal to 1 near 0, zero from 1 onwards and between 0 and 1. Put $d_a=a/\int_0^1\beta(t)\,dt$ and $w_a(r)=\int_0^r\beta(t/d_a)\,dt$. End the disk at $r=d_a+c$ with $c>0$. It is Euclidean at the center, has curvature $\kappa=-w_a''/w_a\ge0$ positive somewhere and a product collar of width $c$. Take its product with the other circle of radius $b$. For the second filling interchange the roles using $w_b$. Orient the fillings to match the labelled boundary.

In each case use spacetime metric $-dt^2+s(t)^2g_0$ where $g_0$ is that product and $s=1+\lambda t>0$ near zero. In inward distance coordinates of $g_0$ the spacetime metrics agree on the whole collar. At time zero $h=0$, $K=\lambda g$, $Z=0$. More generally with $H_t=\dot s/s$, the Einstein tensor in an orthonormal product frame gives
$$
 8\pi\rho=3H_t^2+\kappa/s^2,\qquad
 8\pi p_i=-H_t^2-\kappa_i/s^2,\qquad J_i=0,
$$
where the three sectional curvatures opposite the directions are $0,0,\kappa$ in the order of the disk directions and the circle. This follows by contracting the spatial sectional curvatures $H_t^2+\kappa_i/s^2$ and the vanishing time curvatures $\ddot s/s=0$. Thus the dominant energy condition holds, strictly everywhere when $\lambda\ne0$. In the static case the constraint is strict somewhere.

In the product tangent frame write A for antiperiodic and P for periodic. The contractible meridian has A by the full rotation of the adapted disk frame. The longitudinal circle allows either sign. Thus the first solid torus admits AP and AA, the second PA and AA. The fourth lift PP has odd Arf invariant. Put
$$
 r_{AP}=\frac1{2a},\qquad r_{PA}=\frac1{2b},\qquad
 r_{AA}=\frac12\sqrt{a^{-2}+b^{-2}} .
$$
These are the least absolute Fourier frequencies, since an A shifts its integer by $1/2$. In each case opposite frequencies supply at least two positive slots. On the boundary $F=D-\lambda\Gamma$, $F^2=D^2+\lambda^2$. There is no zero crossing on interpolating the coefficient of $\Gamma$ from $R^{-1}$ to $-\lambda$. The derivative is $\partial_i+\lambda\sigma_i/2$ in parallel orthonormal directions, with the spin signs in the periods. Its squared form has no linear term by integration by parts. Hence for both slots
$$
 \alpha_j^\sigma=\sqrt{r_\sigma^2+\lambda^2},\qquad
 (d_j^\sigma)^2=r_\sigma^2+\lambda^2/2,\qquad
 m^\sigma_{(5)}=\pi ab\sqrt{r_\sigma^2+\lambda^2}.
$$

For $a=1,b=2,\lambda=0$ the AP and PA masses are $\pi$ and $\pi/2$. Even on the *same* first filling AA gives $\sqrt5\,\pi/2$. With $\lambda=1/4$ the AP and PA masses are $\sqrt5\,\pi/2$ and $\pi/\sqrt2$, with strict spacetime energy inequalities. No ordinary geometric prescription can agree with the lift-specific readings on every one of these inputs. One may compare AA on the two fillings to check fixed-lift equality directly.

For (U), $r_{AA}^2=r_{AP}^2+r_{PA}^2\ge2\min(r_{AP}^2,r_{PA}^2)$. The common answer is
$$
 m^\circ=\pi ab\sqrt{\lambda^2+\frac1{2\max(a,b)^2}}.
$$
At $(1,2,0)$ this is $\pi/\sqrt2$. It differs from every individual lift. For $\lambda\ne0$ the traces $A=2\lambda$, $B=-2\lambda$ have opposite signs. There is no singularity at $\lambda=0$. The time-dependent product gives a direct test away from a spacelike mean curvature vector. The flat compact torus also has no smooth isometric immersion in Euclidean three-space, since at a farthest point the Hessian of squared distance forces a definite second form. This does not exclude embeddings into other reference spacetimes.

## 5. What is inherited at infinity

For every sphere $\mathcal B$ is a singleton. In the prescribed frame this gives equality with (5) **at each radius**, even when the two levels cross. For clarity we state the precise limit used, following [P, §6]. We take both second forms from the spacetime and the future normals specified here. These statements do not assert convergence for arbitrary observers.

On the two-dimensional selected spectral plane use the isometry from a reference pair $U$ given by $P U(U^\dagger P U)^{-1/2}$, where $P$ projects onto the plane and the adjoint uses area average. At finite radii allow fixed tie choices and specified reference axes if that projection loses rank. At large radii the projection is invertible on the trial pair. Express the isometry in ordered eigenvectors to get $V$ of §3.

Use the unit round metric $\omega$ and Cartesian spinor trials. If $g_S/R^2=\omega+O(\epsilon)$ in $C^1$ and $RA/2,RB/2=1+O(\epsilon)$ with $Z=O(\epsilon)$ in angular norm, then $RF$ differs from $D_\omega-I$ by $O(\epsilon):H^1\to L^2$ under symmetric frame identification and the square root density adjustment. The round pair is the constant Cartesian pair, at zero with the other eigenvalues at least one away. It has the two required labels by deforming the reference to $D_\omega$ and translating. The resolvent circle of radius $1/2$ keeps a rank-two cluster with projection error $O(\epsilon):L^2\to H^1$. The slots are the nearest ones in modulus, so the cap is inactive by the contraction inequality. For trials $O(\epsilon)$ from the Cartesian pair in $H^1$, the discarded component contributes quadratically by spectral orthogonality, and the $O(\epsilon)$ Gram error multiplies an $O(\epsilon)$ matrix in scaled units. Thus
$$
 \chi^\dagger M\chi=\frac1{4\pi}\int_S(U\chi)^\dagger F(U\chi)\,dS
                 +O(R\epsilon^2)|\chi|^2 .
$$

At spatial infinity take Cartesian spheres, slice normal, $g=\delta+d$, $d=O_2(r^{-1})$, $K=O_1(r^{-2})$, each controlled derivative gaining one power, and assume convergent ADM fluxes. In the symmetric Cartesian frame take constant spinor components. Then $R=r+O(1)$, $\epsilon=1/r$. The frame connection has linear term $-\tfrac18(\partial_i d_{aj}-\partial_j d_{ai})\sigma_i\sigma_j$ in direction $a$. Contracting with $c_a$ gives the real integrand with Euclidean normal $\nu$ and $\xi_i=\chi^\dagger\sigma_i\chi$,
$$
 \tfrac14(\partial_i d_{ij}-\partial_j d_{ii})\nu^j|\chi|^2
       +\tfrac12\pi_{ij}\nu^i\xi_j+O(r^{-3})|\chi|^2 .
$$
Thus the limit is the ADM matrix, with momentum $-\lim\int\pi_{ij}\nu^i\,dS_0/(8\pi)$ in this $K$ convention.

At null infinity use the [Chen–Wang–Yau convention (1.1)](https://arxiv.org/pdf/1002.0927#page=2),
$$
 -U_0 V_0\,du^2-2U_0\,du\,dr+g_{ab}(dx^a+W^a du)(dx^b+W^b du).
$$
Assume Bondi area gauge $\det g=r^4\det\omega$ near the cut, $r^{-2}g=\omega+C_0/r+O(r^{-2})$, $U_0=1+O(r^{-2})$, $V_0=1-2m_B/r+O(r^{-2})$, $W=w/r^2+O(r^{-3})$, with two angular and one scaled radial derivatives. Use the half-sum of $\partial_r$ and $2(\partial_u-W^a\partial_a-(V_0/2)\partial_r)/U_0$. Differentiating area and computing the mixed connection gives $A=2/r$, $B=2(V_0/r+\operatorname{div}_\omega W)/U_0$ and $Z_a=(\partial_aU_0-g_{ab}\partial_r W^b)/(2U_0)$. Hence $R=r$, $\epsilon=1/r$, $RB/2=1+(-2m_B+\operatorname{div}w)/r+O(r^{-2})$ and $Z=w^\flat/r+O(r^{-2})$. Transport the Cartesian trials by the angular symmetric frame. The metric term of the first Dirac variation is proportional to $(C_0)_{ab}c_a\nabla^\omega_b\chi$ and vanishes by $\nabla^\omega_b\chi=-c_b\chi/2$ and trace freedom. Spin connection variations are real multiples of skew-Hermitian $c_a c_1c_2$. For $p=x\cdot\xi$ on the unit sphere, the resulting limit of the quadratic form is
$$
 \frac1{4\pi}\int\left[(2m_B-\operatorname{div}w)(|\chi|^2-p)/2+
                                  w\cdot\nabla p/2\right]d\omega .
$$
The two shift terms cancel by integration by parts. Polarization gives the Bondi–Sachs matrix $\int m_B(I-x\cdot\sigma)\,d\omega/(4\pi)$.

These checks use the specific asymptotic hypotheses of [P]. The new part at infinity is the exact reduction to that measurement. The physical choice of observer at finite radius, monotonicity, rigidity of the interior and a general comparison with other definitions remain separate questions.
