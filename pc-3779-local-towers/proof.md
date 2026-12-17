# A local inverse theorem for imperfect scar towers and a correlation bound for their revivals

Denis Titov · Independent researcher · PC-3779

## 1. Setting and claims

The desired decomposition is one-sided. Each $P_\alpha$ is an orthogonal projector, and $B_\alpha P_\alpha$ need not separately be Hermitian. The total Hamiltonian and the reference Hamiltonian are Hermitian. A patch may carry several terms, with uniformly bounded multiplicity. No mutual orthogonality between different projectors is assumed.

Consider $N\ge2$ sites with on-site space $K=\mathbb C^q$, $q\ge2$. Take a common subspace $U\subset K$ of dimension at least two. Write $V_0$ for an isometry onto $\operatorname{Sym}^N U$. A local reference Hamiltonian $Z$ is specified. In the basic tower, $U$ is a qubit, $V_0$ maps the tower basis to Dicke states, and
$$
Z=E_0 I+\omega\sum_i |1\rangle\langle1|_i,\qquad ZV_0=V_0D,\qquad D_{nn}=E_0+n\omega .
$$
Local rotations, momentum twists and fixed-depth bounded-range unitary circuits are allowed by conjugation. For more general $U$ the inverse theorem is for the entire symmetric subspace, with no equal-spacing assumption needed. For a revival application use a tower with a specified identification and check the residual of $Z$ on it.

Let $A=H-Z$ be given as a sum of local terms, on sets of at most $k$ sites and diameter at most $R$, with bounded neighborhood sizes, bounded incidence and norm at most $J>0$ per term. A scalar can be spread over sites. Constants below may depend on these fixed geometry bounds and on $q,k$, never on the volume or on the spectral gaps of $H$. We assume the one-site patches can be padded by one nearby site with bounded overlap, as on bounded-degree connected lattices.

For unit $z\in U$ write $\Omega_z=z^{\otimes N}$, $a(z)=\langle\Omega_z,A\Omega_z\rangle$. Define a computable seminorm, also for non-Hermitian operators, by normalized unitary-invariant integration
$$
 \sigma(A)^2=\int\left(\|(A-a(z)I)\Omega_z\|^2+
             |a(z)|^2/N\right)d\nu(z).
\tag{1}
$$
For the first term only overlapping patches contribute after centering. The second uses the sum of local means. The integrals are finite-degree moments in a fixed number of variables. In particular $\sigma(A)\le\|AV_0\|$.

**Theorem 1.** There is a decomposition
$$
 H=Z+\sum_\alpha B_\alpha P_\alpha,\qquad
 P_\alpha=P_\alpha^\dagger=P_\alpha^2\ne0
\tag{2}
$$
with **both** factors local on the same bounded patch $X_\alpha$, bounded incidence, $\|B_\alpha\|\le C J$, and
$$
 e_i=\sum_{\alpha:\ i\in X_\alpha}\|B_\alpha\|\,\|P_\alpha V_0\|,\qquad
 \sigma(A)/\sqrt2\ \le\ \|e\|_{\ell^2}\ \le\ C\sigma(A).
\tag{3}
$$
The lower bound holds for every such decomposition with this reference. The construction also has
$$
 \left(\sum_\alpha\|P_\alpha V_0\|^2\right)^{1/2}
 \le C\sigma(A)/J .
\tag{4}
$$
For a periodic lattice with a fixed unit cell, invariant interactions and a sufficiently large torus, it can be chosen with
$\max_\alpha\|P_\alpha V_0\|\le C_{\rm cell}\,\sigma(A)/(J\sqrt N)$.
Only this last refinement requires periodicity. If $AV_0=0$, every retained term annihilates the local symmetric input exactly. For the exact full on-site symmetric case, strict locality of the one-sided annihilator already follows from [Han, Section 3](https://github.com/youn34756-ship-it/PC-003778/blob/f2cbc535af0ba7092bddb13a34e34a04fe9b0cd6/PROOF.md). Here we give a different proof suited to volume-independent stability, and allow a common subspace of the site space.

**Approximate inputs.** The decomposition is independent of a proposed isometry $V$ tested against this reference. Section 5 gives conditions on $V$ for the conclusion, including towers not close to $V_0$ in global norm. Section 6 treats revival bounds for any decomposition of the form in the question. The distinctions between one-sided terms, a Hermitian correction and a general tower are essential.

## 2. A local polynomial lemma

On a patch $X$ of size $m$, let $T_X$ project onto $\operatorname{Sym}^m U$ inside $K^{\otimes X}$. Define the fully transverse output
$$
 \mathcal L_X(F)(z)=\left(\bigotimes_{i\in X}(I-|z\rangle\langle z|)\right)F z^{\otimes m}
 \quad(\|z\|=1).
$$

**Lemma.** If this vanishes identically, then
$$
 F=F_{\rm dark}+\sum_{i\in X} I_i\otimes F_{X\setminus i},
 \qquad F_{\rm dark} T_X=0 .
\tag{5}
$$
The terms on smaller sets can be selected linearly with bounded norms in terms of $\|F\|$, with constants depending just on the local dimensions. For $m=1$ the smaller operator is a scalar.

**Proof.** The output $p(z)=Fz^{\otimes m}$ is a homogeneous polynomial of degree $m$ with values in $K^{\otimes X}$. Vanishing means that its image in $(K/\mathbb Cz)^{\otimes X}$ is zero for every nonzero $z$. We need polynomial coefficients in a decomposition into outputs with at least one factor $z$. Pointwise orthogonal projection would not suffice for this step.

On the complex projective space of lines in $U$ let $\mathcal O(-1)$ denote the tautological line and $\mathcal Q$ the quotient of the trivial bundle with fiber $K$ by that line. Tensor the two-term resolutions
$[\mathcal O(-1)\to K\otimes\mathcal O]$ of $\mathcal Q$, one for each site, and twist by $\mathcal O(m)$. This gives an exact resolution of $\mathcal Q^{\otimes X}(m)$ since locally each inclusion splits. Its term of homological degree $j$ is a sum, over $j$ removed sites, of copies of $\mathcal O(m-j)$ with the remaining tensor factors $K$. All these terms have zero higher cohomology, and their global sections are homogeneous polynomials of the indicated degrees by [the projective space cohomology formula, Stacks Project, Lemma 30.8.1](https://stacks.math.columbia.edu/tag/01XS).

In particular global sections are exact at degree zero of the resolution. Explicitly, starting with the injective leftmost map, take successive short exact sequences of the images, the next term and the next image. The higher cohomology groups of the images vanish inductively by the long exact sequence. This makes each map onto the next image surjective on sections. Therefore $p$ is a sum of insertions of $z$ into homogeneous vector polynomials of degree $m-1$. Each is a linear map on the smaller symmetric power by polarization. Extend that map by zero off its input space. The remaining difference kills all powers and thus the symmetric subspace, proving (5). A linear right inverse onto the image of the section map is bounded in finite dimension. This also supplies an implementation by linear equations for ordinary monomial coefficients. $\square$

For arbitrary $F$, split off a component $E_X$ in a fixed linear complement of $\ker\mathcal L_X$. The kernel for the $L^2(d\nu)$ output norm is the same by continuity and full support. Finite-dimensional norm equivalence gives
$$
 \|E_X\|\le C_m\|\mathcal L_X(F)\|_{L^2(d\nu)},\qquad
 \|F_{\rm dark}\|+\sum_i\|F_{X\setminus i}\|\le C'_m\|F\|
\tag{6}
$$
on applying (5) to $F-E_X$. For example one can compute the complement using the Gram matrix of $\mathcal L_X$ on matrix units and use its smallest **nonzero** eigenvalue. Only the finite patch is involved. No lower bound on a many-body singular value is needed.

## 3. Quantitative descent in the size of the support

For any sum $G=\sum_X G_X$ on nonempty sets put $b_i=\sum_{X\ni i}\|G_X\|$. On $\Omega_z$, two centered outputs from disjoint sets are orthogonal by product factorization. The centered output norm on each patch is at most the norm of its term. Consequently
$$
 \sigma(G)^2\le
 \sum_{X\cap Y\ne\varnothing}\|G_X\|\|G_Y\|
 +\frac1N\left(\sum_X\|G_X\|\right)^2
 \le 2\sum_i b_i^2.
\tag{7}
$$
The same bound applies with $\|G_X\|$ replaced by any uniform bound on $\|G_X\Omega_z\|$. Taking $G_\alpha=B_\alpha P_\alpha$ gives the lower bound in (3).

Merge terms with identical supports. Suppose the largest currently remaining support size is $m$. For a fixed unit $z$ separate each output site into $\mathbb Cz$ and its orthogonal complement. The sector excited exactly on a particular size-$m$ set $X$ receives a contribution only from $F_X$, the term on that set. All such sectors are mutually orthogonal and perpendicular to the input. Thus for the current remainder $G$,
$$
 \sum_{|X|=m}\|\mathcal L_X(F_X)\|_{L^2}^2\le\sigma(G)^2 .
\tag{8}
$$
Here a patch projector on the complement of $X$ just fixes the unchanged factors. No independent worst-case choice of input for each term has been made.

Use (6) on all size-$m$ terms. Keep the dark pieces, set aside the $E_X$, and merge the smaller terms with the earlier lower layers. The set-aside pieces have $\sum\|E_X\|^2\le C_m^2\sigma(G)^2$. Their sum has seminorm at most a constant times $\sigma(G)$ by (7) and bounded incidence. The dark terms have seminorm zero. Therefore the new smaller remainder also has seminorm at most a constant times $\sigma(G)$ by the triangle inequality for (1). Iterate at most $k$ times. The final scalar $cI$ has seminorm $|c|/\sqrt N$. Divide it equally among the $N$ sites, costing exactly this much in the square-sum of local norms.

No range grows in this descent. Every new set is a subset of an original support. The number of descendants per original term is bounded in terms of $k$ alone. The linear norm bounds in (6) therefore keep all retained operator norms, including the distributed scalars, at most $C J$. The result so far is the exact equality
$$
 A=\sum_X F_{{\rm dark},X}(I-T_X)+\sum_Y E_Y,\qquad
 \sum_Y\|E_Y\|^2\le C\sigma(A)^2 .
\tag{9}
$$
Omit zero terms. The first sum uses nonzero orthogonal projectors whenever a contribution remains. The intermediate sums need not be Hermitian.

## 4. Absorbing the small remainders without changing the reference

For each $E=E_Y$ pad its support to a patch $X$ of at least two sites if necessary, tensoring with identity. Then $I-T_X$ is nonzero. Write $T=T_X$, fix a unit vector $w\perp\operatorname{ran}T$, and take an orthonormal basis $s_j$ of $\operatorname{ran}T$. Set
$\theta=\min(1,\|E\|/J)>0$, $v_j=(w+\theta s_j)/\sqrt{1+\theta^2}$ and $P_y=|y\rangle\langle y|$ for a unit vector $y$. The identity
$$
 E=E(I-T)+\sum_j \frac{|E s_j\rangle}{\theta}
 \left(\sqrt{1+\theta^2}\langle v_j|-\langle w|\right)
\tag{10}
$$
has the required form. Each $\langle v_j|$ term may be right multiplied by $P_{v_j}$ and each $\langle w|$ term by $P_w$. The coefficients have norm at most $\sqrt2\max(J,\|E\|)$. The only imperfect projectors have
$\|P_{v_j}V_0\|\le\theta/\sqrt{1+\theta^2}$ since $P_wV_0=0$. Thus their individual products of coefficient norm and leakage are at most $\|E\|$. There are boundedly many terms per patch. Equations (9)–(10) give (2), the upper bound in (3) and (4). This last splitting uses cancellations and does not assert that each summand is a Hamiltonian. The small-remainder result (9) precedes this splitting.

In a fixed unit cell the operations can be performed identically on translated shapes by choosing one ordering, right inverse and padding per orbit. The action on every nonempty bounded patch is free under cell translations on sufficiently large tori, since a small patch cannot contain an orbit of a nonidentity translation. Thus each local squared error is repeated a constant times $N$ in (4), giving the asserted maximum bound. A fixed-depth circuit conjugates the final factors, preserving projector errors and increasing only the patch constants. In that case apply (1) in the undressed coordinates.

### Why the Hermitian qualification is important

There is no general version of (9) requiring the **sum of the corrections** to be Hermitian with uniformly small square-sum cost. On a periodic qubit chain let $j_i=\cos(2\pi i/N)$ and
$$
 A=\sum_i j_i\,\mathrm i\big(|10\rangle\langle01|-|01\rangle\langle10|\big)_{i,i+1}.
$$
On every Dicke state it acts as $\mathrm i\sum_i d_i n_i$, where $d_i=j_i-j_{i-1}$ and $n_i=|1\rangle\langle1|_i$. This follows by comparing the amplitudes of configurations differing by a swap. For weight $n$ the squared norm is
$n(N-n)\sum_i d_i^2/[N(N-1)]$ by sampling without replacement. Different weights stay orthogonal. Thus $\|AV_0\|=O(N^{-1/2})$.

Suppose a Hermitian correction $E=\sum_X E_X$ with bounded range and incidence satisfies $EV_0=AV_0$. In the one-excitation subspace let $C_{ik}$ be the imaginary parts of its matrix entries. They are real antisymmetric with row sums $d_i$, by acting on the uniform one-excitation vector. Over a half-circle interval from site 1 to $\lfloor N/2\rfloor$ the total row sum is $j_{\lfloor N/2\rfloor}-j_0$, of order one. Only terms crossing its two ends can contribute. Indeed off-diagonal entries require both changed sites in the same term, and the entries inside cancel by antisymmetry of the total. Bounded incidence and range force at least one local norm to stay of order one. This would contradict the square-sum bound in (9). No such obstruction applies to the one-sided decomposition.

## 5. Conditions on a proposed tower

For an isometry $V$ and prescribed $D$ require a local $Z$ with $\|ZV-VD\|\le\epsilon_{\rm ref}$. Test
$$
 \eta_X=\|(I-T_X)V\|
$$
on the bounded patches in the construction, including padding, in the undressed coordinates. The largest eigenvalue of $V^\dagger(I-T_X)V$ is $\eta_X^2$. The construction never uses the unknown projectors of a proposed decomposition as input. It suffices that (1) and these local errors have the desired smallness. More precisely for each factor in (2),
$$
 \|P_\alpha V\|\le\eta_{X_\alpha}+\|P_\alpha T_{X_\alpha}\|.
\tag{11}
$$
The second term is zero on the dark factors and at most $\theta$ on the tilted ones. Thus the root sum of squared errors for $V$ is at most $C(\sigma(A)/J+(\sum_X\eta_X^2)^{1/2})$ with the same bounded multiplicities. The maximum bound in the periodic case becomes $\max_X\eta_X+C_{\rm cell}\sigma(A)/(J\sqrt N)$.

One sufficient link to the residual $\delta=\|HV-VD\|$ when $ZV_0=V_0D$ for the full tower is
$$
 \sigma(A)\le\|AV_0\|\le\delta+\|ZV-VD\|+\|A\|\,\|V_0-V\|.
$$
The local criterion (11) does not require this last bound or small global norm distance. In particular, on the undeformed Dicke tower with Zeeman $Z$ one has $\eta_X=0$ and $\sigma(A)\le\delta$ itself. For towers with fewer levels in the same symmetric sector (11) still applies with the full-space test (1), but a small residual on only those levels need not control (1).

**Residual alone cannot suffice.** Put a clock qubit at one site and pair the other $2m$ sites into Bell pairs at separations tending to infinity on a ring. Take the two clock levels tensored with these pairs as the tower. The Hamiltonian can be $\omega n_{\rm clock}$ plus the sum of opposite on-site number fields on the two ends of each pair. The residual is zero. Yet the maximally mixed tower has exactly maximally mixed reductions on every fixed-diameter patch for large $m$. A nonzero local projector on $s$ qubits then has $\|P_X V\|^2\ge2^{-s}$ by averaging over the two levels. No nontrivial family of bounded-patch projectors can have errors tending to zero here. This is an obstruction to inferring projector structure from a residual alone, even though choosing the entire Hamiltonian as a reference and using an empty sum would always be vacuous.

## 6. Revival fidelity and spatial correlations

This part holds independently for any decomposition (2) with $Z=H_{\rm ref}$. Take a specified unit tower vector $\psi$, put $u_s=e^{-isD}\psi$, $\xi_s=V u_s$, $C_s=I-|\xi_s\rangle\langle\xi_s|$, and define
$$
 q_0(s)=C_s(ZV-VD)u_s,\qquad q_\alpha(s)=C_s B_\alpha P_\alpha \xi_s,\qquad
 \Gamma_{\alpha\beta}(s)=\langle q_\alpha(s),q_\beta(s)\rangle .
$$
This is a connected correlation matrix for the local errors. Its entries are expectations of $K_\alpha^\dagger K_\beta$ minus products of expectations, $K_\alpha=B_\alpha P_\alpha$. For $t_l=2\pi l/\omega$, $l$ a positive integer, let
$$
 F_l=|\langle V\psi,e^{-it_lH}V\psi\rangle|^2.
$$
Then
$$
 1-F_l\le
 \sin^2\left(\min\left\{\pi/2,
   \int_0^{t_l}\left(\|q_0(s)\|+
      \sqrt{\mathbf 1^\dagger\Gamma(s)\mathbf 1}\right)ds\right\}\right).
\tag{12}
$$

Indeed the curve $e^{isH}\xi_s$ has derivative $\mathrm i e^{isH}(HV-VD)u_s$. The length after removal of the instantaneous phase bounds the angle $\arccos\sqrt{F_l}$ between the endpoint rays since $u_{t_l}$ differs from $\psi$ by just a phase. To see the length bound, choose the phase continuously so the tangent is orthogonal to the curve. Its length bounds the real unit-sphere angle, which in turn bounds the ray angle. The speed is $\|q_0+\sum_\alpha q_\alpha\|$. Apply the triangle inequality only between the reference and the entire sum. One may also use the exact speed, bounded by $\delta$, or the smaller of the available bounds at each time.

Write $b_\alpha=\|B_\alpha\|\|P_\alpha V\|$. Suppose at all times of one ideal period
$|\Gamma_{\alpha\beta}(s)|\le b_\alpha b_\beta c_{\alpha\beta}$ with symmetric nonnegative entries of row sums at most $K_N$. This can also be imposed on the period averages of the absolute entries. Then
$$
 1-F_l\le \min\left\{1,\ t_l^2
  \left(\epsilon_{\rm ref}+\sqrt{K_N\sum_\alpha b_\alpha^2}\right)^2\right\}.
\tag{13}
$$
Use $2b_\alpha b_\beta\le b_\alpha^2+b_\beta^2$ and Cauchy–Schwarz in time, exploiting periodicity of the rays. This condition involves only the known ideal orbit and two-patch expectations. With $O(N)$ bounded terms of error at most $\varepsilon$, summable normalized correlations yield loss $O(t_l^2 N\varepsilon^2)$ for exact reference action. On a $p$-dimensional cubic system of side $L$, decay as $(1+\operatorname{dist})^{-s}$ gives $K_N=O(1)$ for $s>p$, $O(\log(2L))$ for $s=p$, and $O(L^{p-s})$ otherwise for $0\le s<p$. These estimates follow by shell counting with bounded incidence. Correlation decay is an extra hypothesis, not a consequence of a scar.

### Sharpness test with the same individual errors

Put an extra flag qubit at each of $N$ sites. Use the Dicke tower on the original spins, tensored with a fixed flag state. The reference counts original spins at spacing $\omega$, and the remaining Hamiltonian is $b\sum_i |1\rangle\langle1|_i$ on the flags. Compare the product flag state $(\sqrt{1-p}|0\rangle+\sqrt p|1\rangle)^{\otimes N}$ with the correlated state $\sqrt{1-p}|0^N\rangle+\sqrt p|1^N\rangle$, $0<p<1$. Both have $\|P_i V\|=\sqrt p$. For every tower superposition the exact revival fidelities are respectively
$$
 [1-4p(1-p)\sin^2(bt_l/2)]^N,\qquad
 1-4p(1-p)\sin^2(Nbt_l/2).
$$
The centered sums of squared amplitudes including cross terms are $b^2p(1-p)N$ and $b^2p(1-p)N^2$. They are exactly the leading loss coefficients after division by $t_l^2$ in the small-phase expansion at fixed $N$, and the two scalings persist along sequences with $N|b|t_l\to0$. One cannot replace the correlation hypothesis by the individual errors alone. Taking $p$ small also makes both sets of local errors small.

## 7. Sparse Dicke data suffice, even at unknown energies

The second question in the outlook of [Omiya, v2](https://arxiv.org/abs/2601.11806v2) suggests restricting to even Dicke levels. [Han](https://github.com/OpenRSI-Foundation/physics-commons/issues/278) already treats the exact annihilator for the even occupations, including higher local dimension and a sharp uniform interval bound. Our sampling statement uses any separated set of sufficiently many levels for stability, and does not require their energies as input. In this section we specialize to qubits. Work before circuit dressing. Let $D_n$ here denote the **state** of weight $n$, $0\le n\le N$, and $M=\sum_i n_i$ the number operator. Suppose $H$ itself has the range, strength $J$, cardinality $k$ and incidence bounds of Section 1. Take $N$ sufficiently large for this geometry. In the exact case it suffices that $N\ge 2k$ and at least one pair lies in no common interaction support.

* If **any** $2k+1$ distinct $D_n$ are exact eigenstates of $H$, even at unspecified energies, the entire Dicke tower consists of eigenstates and the energies are affine in $n$. The exact local conclusion of Theorem 1 follows for this affine reference, with no weight-preservation assumption on the terms.
* Suppose instead that the tested states have energy standard deviations at most $\epsilon$, and that their distinct filling fractions $n/N$ have minimum separation $a>0$. Write $g_n=\langle D_n,H D_n\rangle$ and let $\ell(n)$ be the line through $(0,g_0)$ and $(N,g_N)$. With constants depending also on $a$,
$$
 \max_n\|(H-g_n)D_n\|\le C\epsilon,\qquad
 \|(H-\ell(M)) V_0\|\le C\sqrt N\epsilon,\qquad
 \sigma(H-\ell(M))\le C\epsilon .
\tag{14}
$$
Thus (3)–(4) apply without the $\sqrt N$ loss in the local cost. If the tested residuals were already bounded by $\epsilon$ with respect to a **specified affine** law, the middle bound improves to $C\epsilon$ with that law. In particular a regularly spaced sub-tower with the corresponding positive spacing may use Section 6 directly. An affine law inferred from variances alone can be constant or decreasing. Nonzero spacing with an appropriate choice of ordering must be checked for revivals.

**Interpolation.** For an operator on $s$ sites its diagonal Dicke expectation is a polynomial in $n$ of degree at most $s$. A computational matrix unit connecting two strings with different weights contributes zero. Between two strings each of weight $r$ it contributes
$$
 \binom{N-s}{n-r}/\binom{N}{n}
 =\frac{(n)_r(N-n)_{s-r}}{(N)_s},
$$
with falling factorials and the usual zero convention. Consequently $g_n$ has degree at most $k$, and $v_n=\langle D_n,H^2 D_n\rangle-g_n^2$ at most $2k$, including disjoint support pairs. Lagrange interpolation at the tested fractions gives $\max_n v_n\le (2k+1)a^{-2k}\epsilon^2=:\nu^2$. If the sample variances vanish, separation is immaterial. For an already specified line apply the same argument to $\|(H-\ell(M))D_n\|^2$. The column errors at different $n$ can add in a fixed output weight only from the at most $2k+1$ input weights within $k$. Cauchy–Schwarz at each output weight gives the operator bound with just a further $\sqrt{2k+1}$ factor. The same reasoning gives
$\|(H-G)V_0\|\le\sqrt{2k+1}\nu$ for $G=g(M)$ with values $g_n$.

**From variance to curvature.** Remove all number-changing components by averaging $H$ over conjugation by $e^{itM}$ for one period. Call the resulting operator $H_c$. Each term keeps its support and $(H_c-G)D_n$ is orthogonal to the full Dicke space, of norm at most $\nu$. Different weights remain orthogonal, so $\|(H_c-G)V_0\|\le\nu$.

Put $z=\sqrt{1-p}|0\rangle+\sqrt p|1\rangle$, $w=-\sqrt p|0\rangle+\sqrt{1-p}|1\rangle$. In $H_c\Omega_z$ take the coefficients $u_{ij}$ with exactly sites $i,j$ replaced by $w$. There are $L=\binom N2$ possible pairs, at most $s=O(N)$ of which lie in a common support. Only such pairs can have nonzero coefficients. The corresponding coefficients of $G\Omega_z$ are all the same number $h$. Orthogonality of the difference to the equal sum of the pair states gives $\sum u_{ij}=Lh$. Bessel's inequality gives $\sum|u_{ij}-h|^2\le\nu^2$. Summing the deviations on the allowed pairs gives
$$
 (L-s)|h|\le\sqrt s\,\nu .
\tag{15}
$$
Here $s$ counts the actual allowed pairs. For zero variance, one missing pair already forces $h=0$. For the uniform estimate take $N$ large enough that $s\le L/2$.

Write $f(p)=\mathbb E_{n\sim{\rm Bin}(N,p)}g_n$. Directly expanding the two replaced sites and differentiating the binomial polynomial twice gives
$$
 h=p(1-p)\mathbb E_{r\sim{\rm Bin}(N-2,p)}(g_{r+2}-2g_{r+1}+g_r)
 =\frac{p(1-p)}{N(N-1)} f''(p).
$$
Thus $|f''(p)|\le C\sqrt N\,\nu$ on $[1/4,3/4]$. Since $f$ has degree at most $k$ by binomial factorial moments, the power coefficients of $f(p)-\ell(Np)$ are bounded by $C_k\sqrt N\,\nu$ with the geometry constant understood. Indeed all norms on the fixed-degree space with zero endpoint values are equivalent, including the maximum absolute second derivative on that interval. Affine $f$ gives zero difference directly.

To recover $g_n-\ell(n)$ replace each $p^j$ in that polynomial by $(n)_j/(N)_j$. This is exact by the factorial moments and uniqueness of coefficients in the degree-$N$ Bernstein basis. These ratios lie in $[0,1]$ and have successive differences bounded by $j/N$. Hence
$$
 |g_n-\ell(n)|\le C\sqrt N\,\nu,\qquad
 |(g_{n+1}-\ell(n+1))-(g_n-\ell(n))|\le C\nu/\sqrt N .
$$
The first bound gives the operator estimate in (14). The second bounds the standard deviation of $G-\ell(M)$ in any coherent product by $C\nu$, using binomial variance at most $N/4$ and the identity expressing variance as half the mean squared difference of independent copies. The mean divided by $\sqrt N$ is also bounded by $C\nu$. Together with $\sigma(H-G)\le\sqrt{2k+1}\nu$ this proves (14). The reference has bounded strength after distributing its constant, since both endpoint energies are $O(NJ)$.

**Size loss and boundary tests.** On a cycle take $H=\sum_i n_i n_{i+1}$. Its expectations are $g_n=n(n-1)/(N-1)$. No affine function fits both ends and the middle with maximum error $o(N)$, by taking the middle value minus its linear interpolation from the ends. Yet all standard deviations are $O(\sqrt N)$. Indeed the corresponding classical energy on a uniform weight-$n$ string changes by at most four under any transposition. Reveal the bits in order. The two possible conditional completions at each step can be coupled by swapping the current bit with a uniformly chosen opposite bit in the remaining string, so each martingale difference is bounded by four. Orthogonality gives variance at most $16N$. This proves sharpness in order of the middle estimate for unknown energies, even after rescaling the entire interaction. Two endpoint tests alone cannot guarantee completeness since they have zero variance here. Conversely on a complete graph, a quadratic function of $M$ can have zero variance at every level while violating affine spacing. The missing-pair hypothesis has content.

**Matching the small projectors in the exact case.** For any patch let $S_X$ be the sum of the one-site projections off $U$ and the pair antisymmetric projectors $(I-\mathrm{Swap}_{ij})/2$ within the patch. Its kernel is exactly the local symmetric space, by positivity and generation of permutations by transpositions. Thus $F_{\rm dark}=F_{\rm dark} S_X^+ S_X$ with the finite patch pseudoinverse. Expanding the sum gives only one-site and two-site projectors, with uniformly bounded local prefactors. Zero terms are dropped. This reduction is for exact dark terms. The small tilted projectors in (10) can use the whole bounded patch.
