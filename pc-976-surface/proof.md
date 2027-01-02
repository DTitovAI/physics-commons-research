# A continuous surface prescription for energy and momentum

[Scope](README.md) · [Limits](ends.md) · [Tests of the definition](geometry.md) · [Obstruction for the prior rule](split.md)

## 1. Statement

Let $S$ be a smooth closed connected orientable spacelike two-surface in a time-oriented four-dimensional spacetime. Fix future and outside. Use its metric, its two second forms and normal connection. Any genus is allowed. There are no expansion signs, reference embedding equations, curvature bounds, analyticity conditions, nonzero shear requirements or spectral separation hypotheses on $S$. For a boundary with several components see [the direct sum convention](union.md).

The rule below assigns a Hermitian form on a two-dimensional Hilbert space with specified reference axes. Its components are $M=EI-\mathbf P\cdot\boldsymbol\sigma$ in an orthonormal frame. Changing axes rotates the vector. We use signature $(-+++)$ and $G=c=1$.

* If $S$ bounds a smooth compact connected oriented spacelike filling with the initial-data dominant energy condition, $M$ is positive semidefinite and $m=\sqrt{\det M}$ is real and nonnegative. Every compact spacelike Minkowski filling gives zero.
* For a symmetry sphere with nonnegative Misner–Sharp mass the energy and mass equal that value. The spatial momentum vanishes in the symmetry frame. This includes trapped, marginal and reverse-oriented spheres.
* The components tend to the full ADM and Bondi–Sachs four-momenta in the [specified asymptotic classes and axes](ends.md). The selected observable is continuous along smooth data families in the sense of §5, also where an entire light deformation vanishes or the two-level plane loses its gap. [Explicit dynamical families](geometry.md) include both phenomena of sign-changing expansions and loss of a normal chart.

* On [small spatial geodesic spheres](local.md), the leading term gives the local matter current. With vacuum constraints in a neighborhood it instead gives the order-five Bel–Robinson expression (15) in the stated conventions, for arbitrary central slice curvature $K(p)$.
* The [threshold test](rigidity.md) gives a sufficient condition for positive mass in the presence of strict dominance somewhere on a sphere filling. It includes a counterexample at equality.

This is a construction under stated measurement postulates. In particular, a finite rest normal cannot be selected continuously everywhere from the boundary geometry. The response can nevertheless be continuous. A global system of axes transported by spacetime parallelism, uniqueness among all definitions, and a converse flatness theorem are outside the assertion.

## 2. Frames and ordered levels

Use $R^2=|S|/(4\pi)$, $\gamma=g_S/R^2$, the normalized area average $\langle\cdot\rangle$, and $\|A\|_{\rm av}=(\langle |A|_{\rm HS}^2/2\rangle)^{1/2}$ for two by two tensor fields. From an initial unit future timelike normal $n$ and unit outward normal $\nu$ take
$$
 h_{ab}=g(\nabla_a\nu,e_b),\quad K_{ab}=g(\nabla_a n,e_b),\quad
 Z_a=g(\nabla_a n,\nu),\qquad X,Y=R g_S^{-1}(h\pm K_T).
$$
In this paired notation $X$ takes the plus sign. First boost by the unique mean-zero solution of $\Delta_\gamma f_0=-\mathrm{div}_\gamma Z$. A boost $f$ sends $(X,Y,Z)$ to $(e^f X,e^{-f}Y,Z+df)$. Thus the co-closed data are fixed up to a constant boost. In this frame form
$$
 b_*=\|X\|_{\rm av}\|Y\|_{\rm av},\qquad
 c_*=\langle (\mathcal K_\gamma)_+\rangle,                       \tag{1}
$$
where $\mathcal K_\gamma$ is Gaussian curvature. Both numbers are invariant. If $b_*=0$, return $M=R c_* I/2$ directly. If precisely one ray tensor is nonzero, normalize that one to norm one by the residual boost as in [the exceptional rule](optical/observer.md). This supplies a normal in which to realize the scalar reading locally. If both vanish, constant boosts stabilize the data. The reference answer still equals the displayed scalar matrix. For a tangent realization in that case one must specify a comparison observer, and its rest axes realize that matrix. No specific ambient time axis follows from the data.

Otherwise finish with the constant boost $\log\|Y\|_{\rm av}$, fixing the mean squared ingoing optical deformation. This is the unique minimum-connection observer with that normalization by [the optical lemma](optical/observer.md). Retain the letters for the transformed tensors. Write $x=\mathrm{tr}(X)/2$, $y=\mathrm{tr}(Y)/2$ and
$$
 a_0=\sqrt{1+\langle ((x-y)/2)^2\rangle}.
$$
This is the root mean square of the spherical boost factor, using the local half time expansion. It is finite without selecting any modes.

For each intrinsic spin lift $\sigma$ use the operators in [the index and sphere calculation, §§2–4](optical/proof.md). In orthonormal axes with Hermitian Pauli matrices, $\Gamma=\sigma_\nu$, $c_a=-\Gamma\sigma_a$, put
$$
 \mathcal A_a=\nabla^S_a+(h_{ab}c_b+K_{ab}\sigma_b+Z_a\Gamma)/2,\qquad
 T=R c_a\mathcal A_a .
$$
Use the average area inner product. Label $u_j$ for $j=0,1,2,3$ by the jumps of the relative negative projection index
$$
 u_j=\inf\{t:\operatorname{ind}(P_*:\operatorname{ran}1_{T<t}\longrightarrow
 \operatorname{ran}P_*)\ge j\},\qquad P_*=1_{RD_S+\Gamma<0}.
$$
Here $D_S=c_a\nabla^S_a$. Labels 0 and 3 are the neighbors of 1 and 2, counting multiplicities. For $j=1,2$ let $v_j$ be the minimum over all lifts of the $j$th ascending singular value of $\sqrt2 R\mathcal A$. There are finitely many lifts. The levels are signed and the $v_j$ are nonnegative.

## 3. Two metric projections

For a Hermitian two by two matrix define $|L|_2^2=\mathrm{tr}(L^2)/2$. Write
$$
 \Pi_{r,s}(L)= rI+(L-rI)\min(1,s/|L-rI|_2),\qquad s\ge0,       \tag{2}
$$
returning $rI$ at zero denominator. This is the unique closest matrix in the closed ball about $rI$ of radius $s$. We use exactly this norm also on pairs of eigenvalues. Both steps act by convex combinations with scalar matrices and commute with rotations of the axes.

Let $\bar u_j=\max_\sigma u_j^\sigma$ and $u=\bar u_1$. Put $H_a(w)=(a^2-(a-w)_+^2)/2$ and
$$
 r= \tfrac12\sum_{j=1}^2 H_{a_0}(\min(\bar u_j,v_j)).
$$
The scalar $r$ uses the mean of the two kinematic readings after taking the largest signed level and least residual bound in each slot. It needs no eigenvectors. When the first maximum $u$ has a unique attaining lift use its four levels and put
$$
 \delta=\tfrac12\min\{u_1-u_0,\ u_3-u_2,\ u_1-\max_{\sigma\ne\sigma_*}u_1^\sigma\}.   \tag{3}
$$
Omit the last entry for a single lift. At a tie for first place set $\delta=0$. This is the distance in independent sup-norm errors of the relevant labels to loss of the winner or of its doublet. Each difference can decrease by at most twice the error, and moving a closest pair to its midpoint attains the threshold. This is a label-space statement, with no assumption that every label perturbation is geometric.

When $\delta=0$ set $L=rI$. When $\delta>0$, on the winning two-plane use an orthonormal eigenpair $\Psi$, and set
$$
 d=\langle|\det\Psi|\rangle,\qquad \ell=\min(\delta,d).
$$
Use unit spin frames. The determinant modulus is independent of the basis of the whole pair. It satisfies $0\le d\le1$ by the pointwise arithmetic-geometric mean inequality and integrated orthonormality. When $d=0$ again set $L=rI$. Otherwise take $a=1/d$, the unique gain giving unit averaged unsigned spin area to $\sqrt a\,\Psi$. See [the spin-area argument](optical/proof.md). The older transport ceiling is unnecessary here. Using **this common** $a$ for both signed levels and the two residual bounds, set
$$
 S_j=H_a(u_j),\quad b_j=H_a(v_j),\quad
 q_1=\min(S_1,b_1),\quad q_2=\min(S_2,b_2,q_1+S_2-S_1).
$$
This is the componentwise greatest ordered pair below the signed and residual bounds that never increases the signed splitting. In particular $q_1=q_2$ if $u_1=u_2$. In its eigenaxes put
$$
 L=\Pi_{r,a_0\ell}\big(\operatorname{diag}(q_1,q_2)\big),\qquad
 \boxed{\displaystyle M=R\,\Pi_{c_*/2,b_*/2}(L)} .              \tag{4}
$$
The second equation applies also when the fallback applies. The first ball limits departures from the unresolved scalar estimate by the smaller of the distinguishable level margin and available spin area in units of the slope $H'_{a_0}(0)=a_0$. The second enforces a joint optical bound on energy and momentum. They are ordered operations. No simultaneous intersection of balls is assumed. The raw spinor bounds are input bounds. In particular a projection toward the optical center can raise a reading.

## 4. Sign, flatness and calibration

For precision, the energy assumption is $\mu=(\mathrm{Scal}+(\mathrm{tr}K)^2-|K|^2)/2\ge |j|$ with $j=\operatorname{div}(K-\mathrm{tr}K\,g)$ on the filling, $K=\nabla n$ in the stated convention. The induced spin lift exists for an oriented three-manifold. By the [index argument](optical/proof.md) and [its detailed domain proof, §3](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md), $u_1\ge0$ on that lift. The key is that the integrated spinor boundary form is nonnegative on interior Witten solutions. Strictly negative allowed traces force a trivial kernel. The elliptic index for those traces equals the signed boundary count, so the count at zero cannot be positive. Normal boosts preserve the kernel dimension by congruence and hence preserve the count. Thus the maximum $u$ is nonnegative even if the winning lift does not extend. We have $r\ge0$ and $0\le q_1\le q_2$ whenever the latter are used. Formula (2) preserves the positive cone when its center is nonnegative. This proves the sign including degenerate cases.

A compact spacelike Minkowski filling has two independent parallel traces in the ambient spin lift. Both $v_j$ therefore vanish, forcing $r=q_1=q_2=0$ wherever used. The flat Gauss equation gives
$$
 \mathcal K_\gamma=\tfrac12\langle\operatorname{cof}X,Y\rangle_{\rm HS},\qquad
 c_*\le \tfrac12\langle |X|_{\rm HS}|Y|_{\rm HS}\rangle\le b_* .   \tag{5}
$$
Indeed $\det(Rh^\sharp)-\det(RK_T^\sharp)$ polarizes to the indicated expression, and the two by two cofactor preserves the norm. The outer ball therefore contains zero, even at $b_*=0$. No achronality assumption is used. We make no extrapolation to arbitrary flat quotients with holonomy.

On symmetry spheres put $X=xI,Y=yI,k=(x+y)/2,b=(x-y)/2$, in the final frame. The [round computation](optical/proof.md) gives $a=a_0=\sqrt{1+b^2}$, $u_j=a_0-k$, $v_j=a_0-|k|$ for $j=1,2$. Thus the two estimates coincide at $(1-xy)/2$ for $xy\le1$. The outer ball has $c_*=1,b_*=|xy|$ and this point lies on its boundary. The formula persists if $xy=0$. Since $xy=|\nabla R|^2$ in spherical symmetry, $E=m=R(1-xy)/2$. This single calculation covers both orientations and both sides of a horizon.

## 5. Axes and continuity

On an isolated winning two-plane, (4) is a spectral endomorphism on that plane. To read its components use any orthonormal reference spin basis there. For example project two comparison trials $W$ with independent projections by the plane projector $P$ and take $PW(W^\dagger P W)^{-1/2}$. Such trials exist locally by taking a basis at the base point and continuing the trials in a bundle identification. If a proposed pair loses rank change charts by a unitary matrix. Scalar answers require no axis choice. This defines a vector in a reference Minkowski space of Hermitian matrices, with spatial comparisons up to rotations induced by basis changes. A change of inertial coordinates there acts by determinant-one congruence. No identification with a prescribed remote tangent space is claimed. Flux comparisons use fixed trials, without fitting axes to the answer.

Along smooth data variations with topology fixed, identify spin lifts locally. The co-closed step varies smoothly by elliptic inversion on mean-zero functions. On $b_*>0$ the final normal varies smoothly. Label continuity at metric changes follows by subdividing the affine reference-to-operator path into common-gap intervals and transporting finite-window counts as in [the index proof, §3](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). The residual levels vary continuously by min-max and the elliptic graph estimate. A gap gives continuous plane projections. Even at internal coincidence, the traceless part tends to zero since its norm is bounded by $(S_2-S_1)/2$. At loss of the external gap, winner or spin area, $|L-rI|_2\le a_0\ell\to0$ on the resolved side and the outer projection is continuous. Finally for every cut
$$
 |M/R-c_* I/2|_2\le b_*/2 .                                     \tag{6}
$$
Both scalar features in (1) are continuous before the possibly unbounded constant boost. At either vanishing tensor (6) gives the scalar limit in **any** orthonormal axes, regardless of any simultaneous spectral collision. In particular no boundedness of the intermediate gain is needed along that path. These statements concern components in continuous frames on regular patches and a common scalar limit at lost patches. They do not assume a globally trivial bundle of spectral planes.

A [local spin-frame realization](frames.md) exists on a nonempty open set for every nonscalar reading. The comparison between different points is part of the spin reference, with no prescription for Levi-Civita transport along an arbitrary curve.

See [the motivation and sharp tests](geometry.md) and [the four-vector proof at both ends](ends.md). The extra cost of imposing ambient covariance everywhere is quantified in [the frame obstruction (12)](frames.md).
