# A sharp exclusion interval and a conditional zero test

This note uses the unboosted **slice frame**, one spin lift induced from a smooth compact connected spacelike spin filling $\Omega$ with connected boundary $S$, and the constraint $\mu\ge |j|$ throughout. It applies to both residual-capped and spherically calibrated readings of the [threshold theorem](proof.md). There is no assumption that unrelated lifts extend to this filling. The estimates below use dimensionful operators. No curvature of the ambient spacetime away from the initial data is inferred.

## 1. The interior constant

Use the Sen derivative $\mathcal D_i=\nabla_i+K_{ij}\sigma_j/2$, $D^K=\sigma_i\mathcal D_i$ and the identity of [#13531, (2)](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). For a smooth solution $D^K\Psi=0$ with trace $\eta$,
$$
 Q(\eta)=\langle\eta,F\eta\rangle_S
 =\int_\Omega\left(|\mathcal D\Psi|^2+
 \tfrac12\Psi^\dagger(\mu I+\sigma(j))\Psi\right)\ge0 .
 \tag{R1}
$$
Take $c=\inf Q(\eta)/\|\eta\|_2^2$ over all such nonzero traces. This is an auxiliary interior bound used in the proof. Computing the measurement itself requires no interior constant.

In fact $c>0$ iff there is no nonzero $\mathcal D$-parallel spinor on $\Omega$. A parallel spinor has $D^K\Psi=0$ and parallel boundary trace, so $F\eta=0$. Conversely, without such a spinor, $\|\Psi\|_{H^1}\le C\|\mathcal D\Psi\|_2$. Otherwise a sequence normalized in $H^1$ has a strongly convergent $L^2$ subsequence, whose limit is parallel. The limit must be zero, and then all first derivatives also tend to zero since the connection term is bounded. Use the trace inequality and (R1). Strict $\mu>|j|$ somewhere is sufficient since (R1) would force a parallel spinor to vanish there.

Use the splitting by $\Gamma$ in the filling frame. Write
$$
 a_\pm=\operatorname{tr}h\ \pm\operatorname{tr}K_T,\qquad
 b_\pm=\max_S(-a_\pm/2).
$$
The diagonal blocks of $F$ are $-a_\pm/2$. The signed numbers $b_\pm$ are upper bounds on these blocks, even if negative.

For either chirality one may solve $D^K\Psi=0$ prescribing the opposite component of its trace provided $b_\pm<c$ for the free component. Indeed the homogeneous boundary problem with trace entirely in that free component is elliptic of index zero. For the intrinsic operator this follows from the complementary local chiral conditions and Green's formula. Both kernels vanish since the normal pairing on one component is definite and zero trace gives vanishing by unique continuation. See [Bär and Ballmann, Example 4.20 and proof of Theorem 6.9](https://arxiv.org/pdf/1307.3021#page=24), using $i$ times the Pauli Dirac operator for their symbol convention. The lower-order $K$ term is compact from $H^1$ to $L^2$, preserving this index. Now $c\|\eta\|^2\le Q(\eta)\le b_\pm\|\eta\|^2$ forces zero trace for a homogeneous solution, and (R1) then forces vanishing. Surjectivity and a smooth extension of the prescribed component give the assertion, with elliptic regularity.

## 2. Two-sided exclusion with sharp endpoints

**Proposition.** If $c>\max(b_+,b_-)$ then
$$
 \operatorname{spec} F\ \subset\
 (-\infty,b_++b_--c]\ \cup\ [c,\infty).
 \tag{R2}
$$
In particular if also $c>0$ and $b_++b_-<c$, set
$$
 \delta=\min(c,c-b_+-b_-)>0.
$$
Each earlier dimensionless reading is at least $R\delta$ and each calibrated reading is at least $(R\delta)^2/4$. These constants are in the slice frame. The positivity persists for each finite observer and in the constrained minima of the threshold theorem relative to any smooth finite reference. No universal lower bound over fillings is asserted.

**Proof.** Take $F\phi=\lambda\phi$, $\lambda<c$, and denote its two components by $p,q$. Solve for a harmonic trace $\eta=(z,q)$ with $q$ fixed. Since $(F-\lambda)\phi=0$ exactly,
$$
 (c-\lambda)(\|z\|^2+\|q\|^2)
 \le \langle\eta-\phi,(F-\lambda)(\eta-\phi)\rangle
 \le (b_+-\lambda)\|z-p\|^2.
 \tag{R3}
$$
Maximizing the right side minus $(c-\lambda)\|z\|^2$ by completing the square gives
$$
 \|q\|^2\le \frac{b_+-\lambda}{c-b_+}\|p\|^2 .
$$
This holds also when the numerator is negative, in which case the inequalities for an eigenvector would be inconsistent. The other component gives the reversed inequality with $b_-$. Neither component can vanish by these two bounds. Multiplying them gives
$$
 0\le(b_+-\lambda)(b_--\lambda)-(c-b_+)(c-b_-)
    =(c-\lambda)(b_++b_- -c-\lambda),
$$
as claimed. The index sign theorem puts both selected labels on the nonnegative side. Also $\sqrt2\|\mathcal A\psi\|\ge\|F\psi\|\ge\delta\|\psi\|$. Apply (2)–(3) of the threshold theorem. The argument works with any certified lower bound $c_0\le c$ satisfying the same strict tests. When one is given, one can simply replace $c$ throughout by $c_0$.

**Sharp model.** In a smooth time-symmetric rotational ball with metric $du^2+r(u)^2d\omega^2$, regular center and $r>0$ away from it, write $R=r(u_*)$, $k=r'(u_*)$ at the cut. Assume the energy constraint. Then $b_+=b_-=-k/R$ and $RF=D_\omega-kI$. Radial parallel identification gives
$$
 D^0=\sigma_\nu(\partial_u+r'/r-D_\omega/r).
$$
This follows from the same hypersurface formula applied on each coordinate sphere. The radial coefficient for a $D_\omega$ mode of eigenvalue $n$ is proportional to $r^{-1}\exp(n\int du/r)$. At the center its order is $u^{n-1}$, excluding all negative modes. Both $n=1$ modes are regular since the angular fields are the Euclidean constant spinor traces and their radial multiplier extends smoothly and evenly. Thus $c=(1-k)/R$. Both edges in (R2) are eigenvalues, $(-1-k)/R$ and $(1-k)/R$. In particular the strict positivity criterion reduces to $-1<k<1$. It includes the inward-decreasing side $-1<k<0$. This is a two-sided **spectral** sharpness statement, with no claim that (3) has optimal constants on spheres.

In the previous [static example](audit.md) $r(u)=u-u^3/3$. At $u=\sqrt2$, $k=-1$, $c=2/R=b_++b_-$ and the left edge reaches zero. The two readings vanish despite strict dominant energy and $8\pi\rho=12$ at the cut. This proves that replacing the strict sum test by a weak inequality cannot ensure positive mass. The example survives every finite boost and every budget containing the original observer.

## 3. A zero criterion from only one sign

**Proposition.** Suppose just one of $a_\pm$ is everywhere nonnegative and positive somewhere. Then, in the induced lift, for either prescription, including any finite critical or supercritical constrained minimum,

* zero mass is equivalent to the existence of at least one nonzero $\mathcal D$-parallel spinor on $\Omega$,
* zero energy is equivalent to two complex linearly independent such spinors.

In particular mass is positive if the constraint is strict somewhere. Two independent spinors force zero curvature of the bulk Sen connection. A single spinor need not do so. This is a statement about initial data, with no global embedding claim.

**Proof.** The boundary kernel of $\mathcal A$ is precisely the restrictions of the bulk parallel fields. For the nontrivial direction take $a_+\ge0$ with a positive patch. The homogeneous problem with free plus component still has no kernel even when $c=0$. Indeed (R1) forces parallelism and zero trace on that patch, hence vanishing. Index zero therefore gives the inhomogeneous solve. Let $\psi$ be a boundary parallel spinor, and prescribe its minus component to obtain harmonic trace $\eta$. As $F\psi=0$,
$$
 0\le Q(\eta)=Q(\eta-\psi)
 =-\tfrac12\int_S a_+|\eta-\psi|^2\le0.
$$
Thus the solution is parallel and $\eta=\psi$ on the positive patch. Both traces are parallel along the connected boundary so this equality extends everywhere. Exchange signs for the other case. No division by a vanishing expansion occurs.

A vanishing $d_j$ detects $j$ boundary parallel fields. A vanishing selected $\alpha_j$ also gives at least $j$ parallel bulk fields under the sign hypothesis by the inclusive-cut index argument of [#13531, §3](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). Thus a zero in slot $j$ is equivalent to at least $j$ bulk parallel spinors. Use the zero sets of (2), and the preserved zeros under the extensions in the threshold theorem. The two-slot distinction follows. This argument does not identify a residual zero on a different, possibly non-extending lift with any bulk field.

**Relation to previous work.** The parallel-spinor implication and the difference between zero mass and zero four-momentum have important precedents. See [Szabados, Theorems 3.7–3.8](https://arxiv.org/pdf/gr-qc/9402005#page=13) on generic two-spheres for the Dougan–Mason definition and [Reall, Theorem 2.6](https://arxiv.org/pdf/2410.11956#page=8) for the extension argument under a strictly converging null direction in a more general theory. The present use is a transfer to the two spectral prescriptions with a separate two-sided estimate (R2). There is no general priority claim.
