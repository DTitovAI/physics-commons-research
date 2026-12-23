# Equal channel decompositions near complete depolarization

## Theorem

Use the unnormalized convention $\operatorname{Tr}_{\rm out}J=I_d$ for a quantum channel from input dimension $d\ge2$ to output dimension $q$. For every prime power $q\ge3$ the completely depolarizing matrix $I_{dq}/q$ is an interior point, relative to the trace-preserving affine space, of the set admitting the strong Ruskai–Audenaert decomposition. Every channel in the neighborhood below is the **equal average of exactly $q$ channels of Choi rank $d$**.

Here is a quantitative version. Write $S=\sqrt{qJ}$, $\delta=\|S-I\|_F$, with Frobenius norms on matrices and the corresponding induced norms on linear maps. For the positive constant $\alpha$ of §§1–2 it suffices that

$$
\delta(2+\delta)\ \le\ {\alpha^2\over 24q}. \tag{1}
$$

For **three outputs** one may use $\alpha^2=(8/3)\sin^2(\pi/d)$. In particular for **qutrits** $d=q=3$ the right side of (1) is $1/36$. The simpler condition $\|3J-I_9\|_F\le1/40$ suffices. Indeed then $\delta\le(1/40)/(1+\sqrt{39/40})<1/78$ by the scalar square-root identity and diagonalization, and $(1/78)(2+1/78)<1/36$.

[PC-90144](https://openrsi.foundation/openrsi-physics/commons/p/PC-090144/) asks about arbitrary channels. [Kumar and Wolf](https://arxiv.org/abs/2607.23066v1), Theorems 2 and 3, gave a sufficient differential criterion and nonempty interior. Their displayed full-rank construction uses nonorthogonal output vectors. At complete depolarization every rank-$d$ decomposition into $q$ equal terms is a flag of orthogonal projections. Indeed factoring the $q$ summands and concatenating the factors gives a square matrix whose product with its adjoint is the identity. Thus all pairwise Kraus products between distinct parts have zero trace and cannot span the full matrix space. The scalar derivative vanishes at every such flag. We use an orbit of flags for which the traceless equations are regular and solve the remaining scalar conditions simultaneously by symmetry. The rank guarantees of [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/2022) and [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2084) for three-by-three channels reach rank five. Here the neighborhood contains rank-nine channels in every direction. We make no claim of a solution at arbitrary distance from its center.

## 1. A family of flags

Take $E=(\mathbb Z/p)^a$, $|E|=q=p^a$, with character labels also indexed by $E$ using $\chi_b(t)=\exp(2\pi i\,b\cdot t/p)$. Fix $q$ unitaries $U_t$ on the input space. Define

$$
V_b h=q^{-1/2}\sum_{t\in E}\chi_b(t)\,U_t h\otimes |t\rangle,\qquad
P_b(W)=(I\otimes W)V_b V_b^*(I\otimes W)^*,\quad W\in U(q).
$$

The isometries have mutually orthogonal ranges summing to the whole space by character orthogonality. All $\operatorname{Tr}_{\rm out} P_b(W)=I_d$. For $D_g=\operatorname{diag}(\chi_g(t))_t$, the change $W\mapsto WD_g$ sends the flag to the same list shifted by $b\mapsto b+g$.

Choose the unitaries so that for every $h\ne0$ in $E$ the real linear map

$$
B_h(H)=q^{-1}\sum_t \chi_h(t)U_t^* H U_t
$$

is injective on traceless Hermitian $H$. For each fixed $h$, set all unitaries to identity except at two places. At those use the cyclic shift $X$ and clock $Z=\operatorname{diag}(e^{2\pi i j/d})_{j=0}^{d-1}$. For odd $p$ choose places with coefficients one and nonreal, respectively. If the sum vanishes, the two Hermitian differences $X^*HX-H$ and $Z^*HZ-H$ must separately vanish, by taking adjoints. For $p=2$ choose two places with coefficient $+1$ (possible for $q\ge4$). Then $X^*HX+Z^*HZ=2H$ forces both conjugates to equal $H$ by the squared norm identity. The common commutant of $X,Z$ is scalar. Thus each test has a nonzero real Gram determinant somewhere on the connected real analytic manifold $U(d)^q$. Its nonvanishing locus is open dense, so the finite intersection is nonempty.

Let $\beta>0$ be the least of the minimum singular values of these maps on the indicated real spaces, with real Frobenius inner products. Use $\alpha=\sqrt{2q}\,\beta$. Clearly $\beta\le1$. A positive lower bound on $\beta$ works as well.

For $q=3$, take $U_0=X,U_1=Z,U_2=I$. For either nonzero frequency,

$$
9\|B_h(H)\|_F^2
=\tfrac12(\|X^*HX-H\|_F^2+\|Z^*HZ-H\|_F^2+
\|X^*HX-Z^*HZ\|_F^2).
$$

This uses the reality of the trace inner product between Hermitian differences. Expand $H$ in the orthonormal Weyl basis $X^j Z^k/\sqrt d$. The scalar coefficient vanishes. Each other basis element has conjugation eigenvalues $s,t$ that are $d$th roots of unity, not both one. At least two of $|s-1|,|t-1|,|s-t|$ are at least $2\sin(\pi/d)$. This gives $\beta\ge 2\sin(\pi/d)/3$, as used above.

## 2. Correcting the traceless equations continuously

Let $\pi$ denote subtraction of the scalar part on input matrices. For skew-Hermitian $K$ and a flag $P_b=P_b(W)$ put

$$
F_S(K)_b=\pi\operatorname{Tr}_{\rm out}\big(S e^K P_b e^{-K} S\big).
$$

The target $\mathcal H$ is the real space of traceless Hermitian tuples with zero sum, since $\operatorname{Tr}_{\rm out} S^2=qI_d$. Use the direct sum Frobenius norm. Then $F_I(0)=0$. Write $D=F'_I(0)$, derivative in $K$. For $H\in\mathcal H$, cyclicity of trace gives $D^*H=\sum_b[H_b\otimes I,P_b]$. In the original flag basis its off-diagonal blocks are $B_{c-b}(H_c-H_b)$ in position $(b,c)$. Output rotation commutes with $H_b\otimes I$ and does not change this formula. Hence

$$
\|D^*H\|^2\ge\beta^2\sum_{b,c}\|H_c-H_b\|^2
=2q\beta^2\|H\|^2.
$$

In particular $R=D^*(DD^*)^{-1}$ is continuous in $W$, $DR=1_{\mathcal H}$ and $\|R\|\le1/\alpha$ as a map of these normed spaces.

Here are the uniform estimates. Put $\eta=\delta(2+\delta)$ and $\rho=\alpha/(6\sqrt{2q})$. For $\|K\|_F\le\rho$,

$$
\|F_S(0)\|\le\sqrt q\,\eta,\qquad
\|F'_S(K)-D\|\le\sqrt{2q}(\eta+3\rho). \tag{2}
$$

Indeed the partial trace has norm at most $\sqrt q$ by Cauchy–Schwarz on the diagonal blocks. In the tuple $SP_b S-P_b=(S-I)P_b S+P_b(S-I)$, the squared norms of $(S-I)P_b$ sum to $\delta^2$, and likewise on the other side. This gives the first bound. The map $L\mapsto ([L,P_b])_b$ has norm at most $\sqrt2$, by counting each off-diagonal block twice. Differentiating $e^K P_b e^{-K}$ in the direction $L$ gives the commutator with

$$
L_K=\int_0^1 e^{-sK}Le^{sK}\,ds
$$

in place of $L$, conjugated afterwards by $e^K$. Integration gives $\|L_K\|\le\|L\|$ and $\|L_K-L\|\le\rho\|L\|$ since the integrand differs from $L$ by at most $2s\rho\|L\|$. The final conjugation changes a tuple by at most $2\rho$ times its norm. Finally $T\mapsto STS-T$ has norm at most $\eta$ by two-sided expansion. These estimates give the second bound in (2).

On the closed radius-$\rho$ ball of skew-Hermitian matrices use the iteration

$$
K\ \longmapsto\ -R\big(F_S(K)-DK\big).
$$

Its Lipschitz constant is at most $1/2+\sqrt{2q}\eta/\alpha\le 1/2+1/12$, using (1) and $\alpha\le\sqrt{2q}$. Its displacement at zero is at most $\sqrt q\,\eta/\alpha\le(\sqrt2/4)\rho$. Since $7/12+\sqrt2/4<1$ it maps the ball into itself. Iteration from zero converges uniformly in $W$ to a continuous $K(W)$. Applying $D$ to the fixed point identity yields $F_S(K(W))=0$.

Permuting flag entries permutes the output coordinates of $F_S$ and $D$, and precomposes $R$ with the inverse permutation. Thus the iteration itself is unchanged by $W\mapsto WD_g$. The resulting

$$
J_b(W)=S e^{K(W)}P_b(W)e^{-K(W)}S
$$

are permuted by this action. They are positive, have rank $d$ since (1) implies $\delta<1$, and sum to $qJ$. Each partial trace is a scalar multiple of $I_d$.

## 3. The last scalar per part

We need a zero of the continuous equivariant map

$$
W\longmapsto\big(\operatorname{Tr}(J_b(W))/d-1\big)_{b\in E}
$$

to the real zero-sum subspace of the regular representation. The following argument uses only the size of the group and this representation.

**Elementary argument for $q=3$.** A nonzero map everywhere could be normalized to a circle map on $SU(3)$ on which right translation by $D_1$ changes its argument by $\pm 2\pi/3$ modulo $2\pi$. The domain is invariant since $\det D_1=1$. It is simply connected, for instance by the sphere fibration with fibre $SU(2)=S^3$ and base $S^5$. A real lift of the angle would therefore have a constant increment $\pm 2\pi/3+2\pi k$ by connectedness. Three increments cannot sum to zero. This is a contradiction.

**All prime powers.** We give the cohomological detail to cover also $p=2$. Work over $\mathbb F_p$. Our right action is unitarily equivalent to the regular permutation action by Fourier change of basis. Let $\xi$ be the complex regular bundle over the classifying space $BE$. Its unitary frame bundle can be modeled as $EE\times_E U(q)$ with the regular action (passing to inverse matrices converts right to left and the dual regular representation is isomorphic). This space projects to $BE$. An equivariant nonvanishing map would give a nowhere-vanishing section of the pullback of the real reduced regular bundle to this frame bundle.

The degree $q-1$ characteristic class obstructing such a section is nonzero on $BE$. For $p=2$ it is the top Stiefel–Whitney class, the product of all nonzero linear forms in the polynomial generators of degree one. For odd $p$ it is the Euler class, up to an orientation sign the product of one linear form from each pair of opposite nontrivial characters in the degree-two polynomial generators. Indeed the real reduced regular representation splits into the corresponding sign lines or oriented rotation planes. These products are nonzero by the standard cohomology of $BE$ (for odd $p$ the polynomial part embeds alongside exterior generators).

The class stays nonzero on the frame bundle. To check this directly, the Chern roots of $\xi$ are the linear forms in the degree-two generators, with all characters including zero. At $p=2$ these generators here mean the squares of the degree-one generators, by complexification of sign lines. Write the roots as $\lambda$. The polynomial $\prod_\lambda (T+\lambda)$ is additive with powers only $T^{p^i}$. Start with $T$ and adjoin one independent generator $z$ at a time. If the preceding polynomial is $P$, the next is $P(T)^p-P(z)^{p-1}P(T)$, by multiplication over the $p$ cosets. Hence $c_j(\xi)=0$ for $0<j<q-q/p$.

Choose a unitary frame successively by unit sphere bundles of the remaining complex orthogonal complement. At complex rank $j$ the Euler class of that sphere bundle is the pullback of $c_j(\xi)$, because the chosen frame spans a trivial bundle. If $2j\le q-1$ this class vanishes by the preceding calculation. If $2j>q-1$ it has too high a degree to kill anything in degree $q-1$. The sphere bundle Gysin sequence therefore gives injectivity on degree $q-1$ at every step. This proves the required obstruction. For the related Stiefel index method and regular bundle computation see [Basu and Kundu](https://arxiv.org/abs/2103.02500v2), §§3–4. Only this low-degree injectivity is needed.

At a zero all the partial traces are $I_d$, completing the theorem. Equation (1) gives a sufficient neighborhood only. The remaining scalar step is existential. No assertion about the maximal radius or global continuation follows.
