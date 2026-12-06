# Material stability of a gapped Maxwell spectral localizer

Denis Titov · [Physics Commons PC-3282](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3282) · [References, scope and reproduction](README.md)

## 1. Marker and conclusions

Fix the real frequency $\omega$. All constitutive tensors below are evaluated at that frequency. Let $W$ be the self-adjoint first-order Maxwell operator on the fixed field space with fixed boundary conditions. Retain its kernel. Let $m I\le M(x)\le m_+ I$ be a bounded, measurable, positive Hermitian multiplication operator, with $m>0$. Use Hermitian Clifford matrices $\Gamma_0,\ldots,\Gamma_d$ on an auxiliary factor, $\{\Gamma_i,\Gamma_j\}=2\delta_{ij}$. Suppress tensor identities. For a probe $x_0$ and fixed $\kappa>0$ define
$$
X=\kappa\sum_{j=1}^d(x_j-x_{0j})\Gamma_j,\quad
Y=X-\omega\Gamma_0,\quad y(x)=\sqrt{\kappa^2|x-x_0|^2+\omega^2}.
$$
Thus $Y^2=y^2 I$. Define the energy-normalized localizer and an unnormalized pencil at zero by
$$
L_M=M^{-1/2} W M^{-1/2}\Gamma_0+Y,\qquad
B_M=W\Gamma_0+M Y.
\tag{1}
$$
The unitary rotation or overall sign used for Clifford conventions is immaterial to gap preservation. We consider the stipulated well-defined marker invariant on gapped paths of these localizers, with any protecting symmetries retained. This includes finite half-signature and its stabilized value when defined by convergent finite signatures. No infinite signature is assigned by subtracting two infinite dimensions. The estimate concerns preservation of the marker, not preservation of a particular eigenfield or of an entire frequency band.

**Material criterion.** On a bounded sample, let $\gamma>0$ be any certified lower bound for $\|B_M^{-1}\|^{-1}$. A Hermitian perturbation $D=\delta M$ preserving positivity along $M_t=M+tD$, $0\le t\le1$, preserves the marker if
$$
b_D=\operatorname*{ess\,sup}_x y(x)\|D(x)\|<\gamma .
\tag{2}
$$
In particular $\|D\|_\infty<\min(m,\gamma/\|y\|_\infty)$ suffices. The path satisfies
$$
\operatorname{gap}(L_{M_t})\ge
\frac{\gamma-t b_D}{m_++t\|D\|_\infty}.
\tag{3}
$$
Section 2 gives an alternative independent of sample radius for local boundaries. Section 3 derives a **continuum** $\gamma$ from finitely many certified residuals, with explicit control of the infinite longitudinal sector and high transverse modes. It applies for nonzero frequency and compact transverse resolvent with the indicated spectral data, including the box example. Section 4 gives sparse implementations. Section 5 certifies a discontinuous dielectric example entirely by rational bounds.

## 2. Keeping the derivative fixed

On a bounded sample take $D(B_M)=D(W)$ and $D(L_M)=M^{1/2}D(W)$ with the auxiliary factor understood. The boundedly invertible congruence
$$
B_{M_t}=M_t^{1/2}L_{M_t} M_t^{1/2}=B_M+t D Y
\tag{4}
$$
is an operator identity on the stated domain. There is no derivative of $M_t$ and there is no commutation of $W$ with the material. In particular no common domain of the normalized $L_{M_t}$ is presumed. Self-adjointness follows from the bounded perturbation in $B$ and invertible congruence. The weighted pencil itself is suggested in [Cerjan–Loring, Section V.C](https://arxiv.org/abs/2411.03515).

The perturbation of the pencil has norm $b_D$, since $D$ commutes with $Y$ and $Y^2=y^2 I$. The triangle inequality gives the lower bound $\gamma-t b_D$ for $B_{M_t}$. A self-adjoint operator bounded below in **norm** has closed and dense range. Inverting (4) gives (3) and a norm-continuous inverse path. In finite dimensions congruence preserves inertia for each $t$. For a continuum marker defined by the gap topology, norm continuity of the inverses gives norm-resolvent continuity. For a marker defined by stabilized discrete signatures one uses the same finite argument at all sufficiently fine resolutions, as detailed below. No inference that an arbitrary single discrete signature equals a continuum invariant is needed.

If a normalized gap lower bound $\mu$ is already available, one may take $\gamma=m\mu$. The following variant is useful for large samples. In all cases a sufficient relative test is
$$
q=\|D Y B_M^{-1}\|<1 .
\tag{5}
$$
It gives $\operatorname{gap}(B_{M_t})\ge(1-tq)\gamma$ by factoring $B_{M_t}=(1+tDY B_M^{-1})B_M$. It also applies for unbounded position when the starting pencil is self-adjoint on $D(W)\cap D(X)$ and the expression in (5) is bounded. The factorization then gives a bounded everywhere-defined inverse of a symmetric operator and hence self-adjointness, as well as a gap-continuous path. The normalized operators use the congruent domains. In the unbounded case we assume the starting realization of (1) on these domains, as well as existence of the indicated marker.

### A radius-independent sufficient estimate

Let $H=M^{-1/2}WM^{-1/2}$, $\epsilon=\|M^{-1/2} D M^{-1/2}\|$ and $\mu\le\operatorname{gap}(L_M)$. Assume the position commutator form is bounded with
$$
\left|2\operatorname{Re}\langle(H-\omega)\Gamma_0 u,Xu\rangle\right|\le c_X\|u\|^2.
$$
For boundary conditions preserved by scalar coordinates on a bounded sample, $c_X\le\kappa m^{-1}\sum_j\|[W,x_j]\|$. Indeed the crossed term is the form of $\Gamma_0[H,X]$ by Clifford anticommutation, and $M$ commutes with coordinates. A first-order curl has bounded coordinate commutators. The same proof applies on a common graph core when the form inequality extends by closure. For other boundaries one can keep (2).

Squaring $L_M=(H-\omega)\Gamma_0+X$ in the sense of norms now gives
$$
\|Y u\|^2\le \|L_M u\|^2+(c_X+\omega^2)\|u\|^2.
$$
Conjugate (4) on both sides by the **initial** $M^{-1/2}$. The resulting operator is $L_M+t M^{-1/2}D M^{-1/2}Y$. Consequently
$$
p=\epsilon\sqrt{1+(c_X+\omega^2)/\mu^2}<1
\quad\Longrightarrow\quad
\operatorname{gap}(L_{M_t})\ge\frac{(1-tp)\mu}{1+t\epsilon}.
\tag{6}
$$
For the denominator use $\|M_t^{1/2}M^{-1/2}\|^2\le1+t\epsilon$. The identity holds also for noncommuting $M,D$. Neither the largest represented curl eigenvalue nor the sample radius appears in (6).

## 3. A finite continuum certificate using the free transverse spectrum

Here $Y$ is bounded and $\omega\ne0$. Write $V=MY$, $B=B_M$ and take
$$
b\ge \|V\|,\quad a=|\omega|m,\quad P=1_{\{0\}}(W),\quad Q=1-P,\quad
d_0\ge\|PVQ\|,\quad C=\sqrt{1+(d_0/a)^2}.
$$
One may always take $d_0=b$. Extend all field projections with the auxiliary identity. Choose $\Lambda>0$ with $F=1_{\{0<|W|\le\Lambda\}}$ finite rank. Equivalently use a known reducing low transverse subspace containing all nonzero frequencies below the cutoff with a certified tail bound $\|W u\|\ge\Lambda\|u\|$ on the remaining transverse space. Write $J_F:F\mathcal H\to\mathcal H$ for the inclusion. Supply a finite-column map $T:F\mathcal H\to D(W)$ with certified **ambient-space** bounds
$$
\|T\|\le t_0,\qquad \|BT-J_F\|\le\eta .
$$
No inverse of the material operator on its longitudinal subspace is required. The following number, when positive, is a valid $\gamma$ in (2):
$$
\boxed{\displaystyle
\gamma=\frac{1-C(\eta+b/\Lambda)}
{a^{-1}+C(t_0+1/\Lambda)} .}
\tag{7}
$$

**Proof.** For a unit domain vector $u$ write $\rho=\|Bu\|$. On $z=Pu$,
$$
\operatorname{Re}\langle z,\Gamma_0 P V P z\rangle
=-\omega\langle z,M z\rangle .
$$
Indeed $\Gamma_0 X$ is skew-adjoint and commutes with $M$, and $P$ commutes with $\Gamma_0$. This argument works even for an infinite-dimensional kernel and discontinuous materials. Since $P W\Gamma_0=0$,
$$
\|Pu\|\le(\rho+d_0\|Qu\|)/a,\qquad
1\le \rho/a+C\|Qu\|.
$$
The latter is the Euclidean triangle inequality on the two component norms. Testing $u$ against the residual columns gives
$$
\|Fu\|=\|J_F^*u\|\le\|T^*Bu\|+\|(BT-J_F)^*u\|\le t_0\rho+\eta .
$$
The complementary transverse part has norm at most $(\rho+b)/\Lambda$ by $\|Wu\|\le\rho+b$. Combining these estimates yields (7). The calculation uses the entire field space, including gradient modes.

**Eventual success for a gapped pencil.** Suppose the nonzero part of $W$ has compact resolvent, with certified low spectral data, and the trial spaces are graph dense in $D(W)$. Choose a fixed cutoff $\Lambda>4Cb$. If $B$ is gapped, $T_*=B^{-1}J_F$ exists, is bounded into the graph domain and has zero residual. Approximate each of its finitely many columns in graph norm. Then $\eta<1/(4C)$ is attainable with bounded $t_0$. Least-squares approximation of the *full* residual also suffices since the inverse controls the error. Once certified, the columns remain valid on all nested refinements by inclusion. Thus the lower bound can be held strictly positive independently of mesh size. This argument concerns existence of a finite certificate when the indicated quantities can be enclosed. It does not require an a priori numerical value of the gap to run the residual test.

## 4. Sparse evaluation and what is certified

**Fixed finite model.** In coordinates with sitewise material blocks and scalar site coordinates, $B_h=W_h\Gamma_0+M_hY_h$ is sparse. Inertia of $B_h\pm s I$, with nonsingular endpoints and identical negative counts, certifies a gap greater than $s$. For a nonorthonormal conforming basis use the compressed forms $B_h$ and the unweighted mass Gramian $G_h$. The tests become $B_h\pm sG_h$. The perturbation form is the compression of $DY$, bounded by $b_D G_h$ in absolute form order. This version uses the integral of the product $M Y$, without assuming that separately projected material and coordinate matrices commute. Normalize by the material Gramian on the same trial space. No dense square root is needed to compare inertias. One must validate pivots, for example by exact arithmetic or verified intervals excluding zero eigenvalues of the pivot blocks. The condition on **one** matrix alone certifies only that discretization.

**Finite tests certifying the continuum.** For a conforming finite family $(\phi_j)\subset D(W)$ with local support form the sparse Gramians
$$
G_{ij}=\langle\phi_i,\phi_j\rangle,\qquad
R_{ij}=\langle B\phi_i,B\phi_j\rangle .
$$
For each orthonormal low transverse mode $f_l$ form $p_{il}=\langle B\phi_i,f_l\rangle$. With coefficient columns $c_l$ for the test vectors, admissible bounds are
$$
t_0^2\ \ge\sum_l c_l^* G c_l,\qquad
\eta^2\ \ge\sum_l\left(1-2\operatorname{Re}(c_l^*p_l)+c_l^* R c_l\right).
\tag{8}
$$
These are Frobenius upper bounds. Smaller operator-norm bounds can use the column Gramians. The columns may be found from sparse least squares and certified independently with outward error bounds on the integrals and coefficient arithmetic. Using a projected residual in place of the norm in (8) could invalidate (7). The number of right-hand sides depends on the fixed cutoff, independently of mesh refinement. Certified free spectral information is an extra input here. In a box it is available by separation of variables. No universal enclosure from an arbitrary mesh and no control of unspecified boundary errors is asserted.

**One common mesh-independent certificate.** For free-mode truncations containing $F$ and reducing $W$ and $\Gamma_0$, (7) applies to the compressed pencil as well. For test columns lying in the truncation, projection only reduces the residual. The kernel coercivity, off-diagonal bound and tail control persist. More generally, for nested such cutoffs converging in graph norm, first approximate the tests strictly within the positive margin of (7). Use that one finite set on every subsequent cutoff. Thus the same radius protects each of these discrete signatures and any eventual value. The sparse graph-residual route in (8) certifies the continuum directly, even if the trial spaces used to find the columns are not reducing subspaces.

## 5. A discontinuous dielectric, with an exact numerical certificate

Work on $(0,\pi)^2$ in a two-dimensional electric-scalar polarization of a perfect conductor. Up to a constant field phase, put
$$
W=\begin{pmatrix}0&A^*\\ A&0\end{pmatrix},\qquad
Ae=(\partial_y e,-\partial_x e),\qquad D(A)=H_0^1 .
$$
Here $W$ has domain $D(A)\oplus D(A^*)$ and is self-adjoint since $A$ is closed and densely defined (the adjoint domain follows by testing the two legs separately). Use Pauli Clifford matrices, $\Gamma_0=\sigma_z$, and set
$$
\omega=1,\quad \kappa=1/50,\quad x_0=(\pi/2,\pi/2),\quad
U=(0,\pi/16)^2,\qquad M=\mathrm{diag}(1+2\mathbf1_U,1,1).
$$
The material is three times as large on the electric component in the corner. The ordinary direct norm comparison to the homogeneous pencil would cost at least $2$ in these units.

The Dirichlet sine functions $e_{nm}=2\sin(nx)\sin(my)/\pi$ for $n,m\ge1$ have $A^*A$ eigenvalue $s=n^2+m^2$. The electric mode and $Ae_{nm}/\sqrt s$ form a transverse pair on which $W=\sqrt s\,\sigma_x$. These pairs span the transverse subspace by completeness in the Dirichlet form domain, since its field part is $\overline{\mathrm{ran}\,A}$. The remaining magnetic space is $\ker A^*$. In particular the kernel projection commutes with $M$ and $PM=P$. We may use the sharper
$$
a=1,\quad d_0=\kappa\pi/\sqrt2,\quad
C=\|y\|_\infty=\sqrt{1+d_0^2},\qquad b=3C,
$$
since $PM\Gamma_0 Q=0$ and $\|PXQ\|\le\|X\|$.

Take $\Lambda=12$, giving 98 pairs and 392 columns including the Clifford spinor. Choose the sparse two-mode inverse
$$
T=\Gamma_0 (W-1)^{-1}J_F,\qquad
(W-1)^{-1}\big|_{nm}=\frac{1}{s-1}
\begin{pmatrix}1&\sqrt{s}\\\sqrt{s}&1\end{pmatrix},\qquad
t_0=1+\sqrt2 .
$$
Each column stays in its own mode pair. For the electric projection $P_E$ the squared row norm of this inverse is $(1+s)/(s-1)^2$. Using $|\sin(nx)|\le n x$ on the corner gives
$$
\|\mathbf1_U P_E T\|^2
\le H_U^2=
\frac{4\pi^4}{9\cdot16^6}
\sum_{n,m\ge1,\ n^2+m^2\le144}
\frac{n^2m^2(1+s)}{(s-1)^2}.
$$
This Hilbert–Schmidt estimate is on the field part, tensored with a Clifford unitary of operator norm one. The residual splits exactly as
$$
BT-J_F= X T+2\mathbf1_U P_E Y T .
$$
Consequently $\eta=d_0 t_0+2 C H_U$ is admissible. This uses actual norms of fields on the patch, including leakage to **all** omitted transverse and longitudinal modes.

[Exact arithmetic](verify.py) gives $H_U\le0.050978911$, $\eta\le0.209319082$, $\gamma\ge0.154279801$ and $\gamma/\|y\|_\infty\ge0.154127758$. Thus every Hermitian multiplication perturbation of norm at most $0.15$ leaves the normalized localizer gapped along the straight path, with gap at least $0.001311692$. This example supplies a nonzero radius in dimensionless units. It does not claim that this reciprocal cavity has a nonzero Chern number. The proof protects whichever defined marker the initial system carries. The separate finite algebra control in [the reproduction notes](README.md) checks a nonzero signature as well.

## 6. Limits of the statement

Equations (2)–(6) do not assume a free transverse spectral table. The computable continuum enclosure (7) uses $\omega\ne0$ and a certified transverse cutoff. At zero frequency (2) still applies to a gapped starting localizer. Nothing here constructs a missing gap, defines a new topological invariant for arbitrary continuum operators, or treats loss, changing domains, or a change in the chosen symmetry class. These are sufficient radii and have not been optimized.
