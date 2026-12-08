# One cycle expansion for analytic Schwinger–Dyson observables on affine complexified lattices

**Denis Titov (DTitovAI) · PC-3707**

## 1. Statement

[Salcedo and Seiler](https://arxiv.org/abs/1809.06888) give a one-variable representation and discuss the higher-dimensional problem. The [lattice sign-problem review](https://arxiv.org/abs/2604.24290) describes the question for complex Langevin (CL). The following is a higher-dimensional theorem with specified hypotheses, test fields, chains and a condition on the tails of the sampling measure. It concerns the full first-order Schwinger–Dyson (SD) identities. Stationarity for a single second-order generator alone is **not** assumed to imply them.

Let $X$ be a smooth complex affine variety of dimension $n$, with a nowhere vanishing regular volume form $\eta$. Examples include products of affine spaces, algebraic tori and $SL(r,\mathbb C)$ link groups, with invariant volume on group factors. Principal affine opens are allowed, with inverses included as coordinates. Fix a closed affine embedding with coordinates $z=(z_1,\dots,z_N)$. Let $P$ be any regular function, with no additivity assumption. Use the weight

$$
 \omega=e^{-P}h\eta,\qquad h=\prod_{i=1}^s f_i^{m_i},\qquad m_i\ge1.
$$

The multiplicities $m_i$ are positive integers. The $f_i$ are regular defining equations of smooth reduced divisors $D_i$, with distinct components and simple normal crossings (SNC) for $D=\bigcup_i D_i$. The empty divisor is allowed. A nowhere-zero regular factor can be absorbed into $\eta$. Deleted algebraic hypersurfaces, including singular ones, may instead be treated as holes by passing to a principal open. Such a deletion does not treat the deleted locus as a finite zero endpoint.

For the construction below choose a sufficiently large integer $q\ge1$ as in Section 3. Fix $0<a\le1$ and $0<b<\infty$. Write $r(z)=\sum_j |z_j|^{1/q}$. Define $\mathcal E$ by restricting functions

$$
 G(z,w)\ \text{entire on }\mathbb C^{N+1},\qquad
 |G(z,w)|\le C\exp(A|w|+B r(z)),\quad 0<A<a,\quad 0<B<b,
$$

to $w=P(x), z=z(x)$. Each function may use its own $A,B,C$. In particular $e^{\lambda P}$ is allowed for every $|\lambda|<a$. With $P$ constant there are still nonpolynomial functions, for instance the series $\sum_{j\ge0}t^{qj}z_1^j/(qj)!$ with $0<|t|<b$ and $z_1$ nonconstant.

Use observables and fields

$$
 \mathcal O=\mathcal E+\sum_i f_i^{-1}\mathcal E,\qquad
 \mathcal V=\left\{\sum_{\ell=1}^k G_\ell V_\ell:
    G_\ell\in\mathcal E,\ V_\ell\text{ regular vector fields on }X,\ k<\infty\right\}.
$$

Only a **sum of individual simple poles** is required. Define

$$
 \mathcal D V=\operatorname{div}_\eta V - V(P)+\sum_i m_i V(f_i)/f_i .
$$

Then $\mathcal D\mathcal V\subset\mathcal O$, and $(\mathcal D V)\omega=d(\iota_V\omega)$. Indeed multiplication by regular functions and differentiation by regular fields preserve $\mathcal E$. The chain rule uses regular coefficients on $X$, while Cauchy estimates on ambient unit polydisks and a slightly larger pair of types absorb derivatives and polynomial factors.

A functional is called continuous here if, after pullback along each $G\mapsto G(z,P)/f_i$ (also $f_0=1$), it is bounded on every weighted sup-norm space above with fixed $A,B$. This specifies the topology without choosing a unique extension or pole decomposition.

**Theorem.** There are finitely many admissible real middle-dimensional chains $\Gamma_1,\dots,\Gamma_d$ with possible finite boundary on $D$ and otherwise rapid decay ends, such that

$$
 T(\mathcal D V)=0\quad\text{for all regular fields } V
 \quad\Longleftrightarrow\quad
 T(O)=\sum_{j=1}^d c_j\int_{\Gamma_j}O\,\omega
 \quad (O\in\mathcal O) \tag{1}
$$

for every continuous linear functional $T$ on $\mathcal O$. The coefficients are unique in a homology basis and independent of $O$. Such a $T$ kills $\mathcal D V$ also for **all** $V\in\mathcal V$. Tangent tests alone give the corresponding theorem on the pole-free space $\mathcal E$.

For expectations against a finite measure carried by $X\setminus D$, absolute integrability of every member of $\mathcal O$ already implies the stated continuity. More precisely for a finite positive measure $\mu$ (or total variation for a complex measure), integrability of this whole test class is equivalent to

$$
 \int \left(1+\sum_i |f_i|^{-1}\right)
 e^{A|P|+B r(z)}\,d\mu <\infty
 \qquad(0<A<a,\ 0<B<b). \tag{2}
$$

In particular (1) is an implication for stationary expectations satisfying these SD tests and tail conditions. Neither the probability of realizing a particular cycle nor correctness for a prescribed physical contour follows from SD alone.

## 2. The algebraic SD quotient including drift poles

Write $R=\mathcal O_{\rm alg}(X)$, $R_+=R+\sum_i f_i^{-1}R$ and $\nabla=d-dP\wedge$. Multiplication by $h\eta$ maps $R$ onto $h\Omega^n(X)$. For tests tangent to all $D_i$, contraction with $h\eta$ gives exactly the global sections of the degree $n-1$ piece of

$$
 K_{\mathbf l}^\bullet
   =\Omega_X^\bullet(\log D)\otimes\mathcal O_X(-\textstyle\sum_i l_i D_i),
 \qquad l_i=m_i+1 ,
$$

with differential $\nabla$. Its top piece is $h\Omega^n_X$. In SNC coordinates the tangent fields have local generators $x_i\partial_{x_i}$ for divisor coordinates and $\partial_{x_j}$ for the other coordinates. This proves both identifications, including at crossings. Thus the regular-observable quotient by tangent SD tests equals $H^n(K_{\mathbf l}^\bullet)$, since affineness kills the higher sheaf cohomology of each term.

**Multiplicity reduction.** For any $l_i\ge1$, increasing $l_i$ by one gives a quasi-isomorphic subcomplex. In the quotient, locally use a generator $\prod x_j^{l_j}$ of the twist. Modulo $x_i$ the operator on the logarithmic coefficient complex is the sum of exterior multiplication by $l_i\,dx_i/x_i$ and tangential terms. Normal log derivatives of regular coefficients and the normal log component of $dP$ vanish modulo $x_i$. Contraction with the log normal $x_i\partial_{x_i}$ divided by $l_i$ contracts this quotient. The computation works in étale coordinates, or directly in the local ring with differentials of a regular coordinate system as basis. Hence it suffices to take $\mathbf l=\mathbf1$.

The complex $K_{\mathbf1}$ is the kernel of restriction of ordinary forms to the components of $D$. In each form degree the sequence from this kernel through ordinary forms, then forms on the $D_i$, their pairwise intersections and so on, with alternating restrictions, is exact. For a basis wedge of coordinate differentials, omit the components whose differential occurs in that wedge. For the remaining coordinates this is the inclusion–exclusion resolution of the ideal generated by their product. Exactness follows monomial by monomial for coordinate planes and by flat base change in étale coordinates. Restrictions commute with $\nabla$. This identifies the complex with the relative twisted de Rham complex of $(X,D,P)$, using the shifted cone of restriction to the nonempty intersections.

**Removing the tangency restriction.** For each $i$ choose a regular field $U_i$ tangent to $D_j$ for $j\ne i$ with $U_i(f_i)=1$ modulo $f_i$. These exist because the normal evaluation map from fields tangent to the other components onto $\mathcal O_{D_i}$ is surjective in crossing coordinates, and global sections are exact on an affine variety for these coherent sheaves. Then

$$
 \mathcal D(g U_i/m_i)=g/f_i+\text{a regular function},\qquad g\in R .
$$

Every pole class reduces to a regular one. Conversely, if $\mathcal D V$ is regular for a regular field, its generic residue on every $D_i$ forces $V(f_i)$ to vanish modulo $f_i$ (the components are reduced). The field is tangent. By linearity the same argument covers sums of SD tests. Therefore

$$
 R_+/\mathcal D\Gamma(X,T_X)
 \ \simeq\ R/\mathcal D\Gamma(X,T_X(-\log D))
 \ \simeq\ H_{\rm dR}^n(X,D,P). \tag{3}
$$

The first isomorphism denotes the inverse of the natural inclusion on quotients. This step explains why using unrestricted fields does not discard the classes attached to finite zero endpoints. It also avoids identifying arbitrary products of drift poles with individual simple poles.

## 3. Admissible chains and how to choose the analytic growth order

We use the existing relative exponential period comparison. More precisely, use [Commelin, Habegger and Huber, Sections 6.3 and 9 and Proposition 10.4, Corollary 10.8 and Proposition 10.9 in this version](https://home.mathematik.uni-freiburg.de/arithgeom/preprints/huber-exp.pdf). See also [Hien, Theorem 5.2](https://arxiv.org/abs/0803.3463) for the absolute period pairing. The comparison is an input here. In our sign convention $\nabla=d-dP\wedge$ pairs with $e^{-P}$. The relative rapid decay group $H_n^{\rm rd}(X,D,P;\mathbb C)$ is finite dimensional and pairs perfectly with (3).

For precision, take a good smooth projective compactification with normal crossings at infinity and the closures of the finite components, resolving $P$ to a map to the projective line. On the real oriented blow-up of the boundary at infinity, keep the interior and the following admitted faces only. Exclude points on any horizontal boundary component. At the remaining faces over infinity keep the direction $P/|P|=+1$. This is the positive-ray version $B^\sharp$ of the relative comparison. Homology is taken relative to the admitted faces and the lift of $D$. The cited comparison allows a basis represented by finite piecewise $C^1$ semialgebraic chains there. Equivalently one can use the total complex on the SNC strata, with the affine cover of $X$ taken to be the single chart $X$. In that model the $X$ part is an $n$-chain with boundary on the finite strata or at infinity. A relative top form from $K_{\mathbf1}^n$ pairs by integrating over this part alone, since its lower-stratum components are zero. We use such representatives, with their orientations and multiplicities. Compact cycles around holes are allowed.

Here is a concrete uniform growth choice. Along each vertical boundary component $E$ let $p_E>0$ be the pole order of $P$, and $s_{Ej}\ge0$ the pole order of the affine coordinate $z_j$ (zero if regular). Take an integer

$$
 q>\max_{E,j} s_{Ej}/p_E ,
$$

using zero for an empty maximum. Near the admitted boundary one has $P$ equal to a unit times a product of inverse coordinate powers with exponents $p_E$. Each $z_j$ is bounded there by a constant times the analogous product with exponents $s_{Ej}$. There are no horizontal components at the admitted points. On each compact chain support approaching infinity this gives $r(z)=O((1+|P|)^\delta)$ for a $\delta<1$, and $\operatorname{Re}P/|P|\to1$. Regular forms and rational coefficients with only boundary poles have at most power growth in the same charts. If no vertical face is used, the chain is compact in $X$.

For $O=G(z,P)/f_i$ the finite pole is canceled by $h$, and this also holds with $f_0=1$. For unit weighted norm of $G$ the absolute integrand in compactification coordinates is bounded at the ends by a polynomial times

$$
 \exp(-\operatorname{Re}P + A|P|+B r(z)).
$$

It tends to zero faster than every power because $A<1$. The finite $C^1$ simplices on the blow-up have bounded parameter derivatives. These estimates prove absolute convergence and continuity of the periods. Primitives $\iota_V\omega$ vanish along $D$ for regular fields and also for fields in $\mathcal V$. At the admitted ends the same decay estimate holds for them and their first derivatives by Cauchy estimates and pole-order bounds. In a smaller open sector around each such end the forms extend by zero along the boundary, allowing ordinary Stokes on the simplices. Thus all indicated SD tests integrate to zero. Alternatively, for analytic fields one may pass from polynomial coefficients by the approximation in Section 4.

On $R_+$ the integration functional descends by (3), and its value on any class equals its value on a regular representative by the pole removal computation. The perfect pairing therefore proves (1) on $R_+$, including uniqueness. The number of chains is $d=\dim H^n_{\rm dR}(X,D,P)$, which may be zero.

## 4. Beyond polynomial observables

**Approximation with growth control.** For $G$ of types $(A,B)$ use the Taylor series with homogeneous parts in the joint variables $(z,w)$. Choose $A<A'<a$, $B<B'<b$ and $\lambda>1$ with $\lambda A<A'$ and $\lambda^{1/q}B<B'$. The degree $j$ part is the $j$-th circle coefficient of $G(\lambda e^{i\theta}z,\lambda e^{i\theta}w)$ divided by $\lambda^j$. Its norm of types $(A',B')$ is at most $\lambda^{-j}\|G\|_{A,B}$. Thus the partial sums converge in a larger allowed space. Restriction to $X$ makes them regular since $P$ is regular. Applying separately to the finitely many numerators proves density in the sense required for the dual. This proof also gives convergence after differentiation and polynomial multiplication by increasing the types slightly once more.

Apply (3) and the period theorem to the restriction of a continuous SD functional. Subtract the resulting **fixed** linear combination of periods. By continuity and the preceding approximation, the difference vanishes on all of $\mathcal O$. Conversely all periods obey all the tests. Independence persists by restriction. The same proof with no poles and tangent fields gives the pole-free assertion. In particular the closed span of SD derivatives in the locally convex final topology is the common kernel of the finitely many periods, by separation. No closed-range assertion for the uncompleted algebraic image on the analytic class is needed.

**Automatic continuity and exact integrability criterion.** Sufficiency of (2) follows directly. Conversely, suppose all these observables are absolutely integrable. For each denominator including 1, and fixed types $A',B'$, the map from the Banach space of weighted entire functions to $L^1(\mu)$ given by $G\mapsto G(z,P)/f_i$ is everywhere defined. It has closed graph: norm convergence upstairs gives pointwise convergence off $D$, and an $L^1$ limit has a subsequence converging almost everywhere. Completeness upstairs follows from uniform convergence on compact sets and the sup bound. The closed graph theorem gives boundedness and hence continuity of the expectation.

In fact boundedness implies (2), with slack in the types. Take $0<A<A'<a$, $0<B<B'<b$. For the monomial $w^j\prod z_\ell^{k_\ell}$ its weighted norm at $A',B'$ is at most

$$
 \frac{j!}{(A')^j}\prod_{\ell=1}^N
       \frac{(q k_\ell)!}{(B')^{q k_\ell}},
$$

by the elementary exponential series. Multiply its $L^1$ estimate by $A^j/j!$ and $\prod B^{q k_\ell}/(q k_\ell)!$, then sum the resulting geometric bounds. By monotone convergence this proves integrability, with each absolute denominator, of

$$
 e^{A|P|}\prod_{\ell=1}^N
  \left(\sum_{k\ge0}\frac{(B|z_\ell|^{1/q})^{qk}}{(qk)!}\right).
$$

The sum in parentheses at argument $t\ge0$ is bounded below by $c_q e^t$ with $c_q>0$. The roots-of-unity filter gives ratio tending to $1/q$ at infinity, and the positive continuous ratio has a positive minimum on a compact interval. This proves the converse. In the pole-free version omit the denominator terms in (2).

The coefficient vector can be recovered by choosing $d$ regular representatives of a basis of (3), evaluating $T$ on them and solving the nonsingular period system. One never divides each period by its own partition function, which can vanish. For a normalized expectation only $\sum_j c_j\int_{\Gamma_j}\omega=1$ is required.

## 5. Examples and checks

**A coupled crossing with four independent cycles.** Take $X=\mathbb C^2$, $\eta=dx\wedge dy$, $h=xy$, $P=x^2+xy+y^2$. Use the four real quadrants with the ambient real orientation and their edges on $D$. They decay for this positive definite real quadratic form. One can compactify via the projective plane and resolve the two complex isotropic directions at infinity, which are disjoint from the real ends. The real ends approach the positive ray.

Writing $I_{ij}=T(x^iy^j)$, tangent tests $x^{i+1}y^j\partial_x$ and $x^iy^{j+1}\partial_y$ give

$$
 2I_{i+2,j}+I_{i+1,j+1}=(i+2)I_{ij},\quad
 I_{i+1,j+1}+2I_{i,j+2}=(j+2)I_{ij}.
$$

At total degree two only $I_{11}$ is free after $I_{00}$. At any total degree $N\ge3$, set $a_k=I_{k,N-k}$. For $1\le k\le N-2$ the recurrences specify $2a_{k+1}+a_k$ and $a_{k+1}+2a_k$ from lower degrees. These independent pairs determine $a_1,\dots,a_{N-1}$ and then both endpoints follow. Thus at most $1,x,y,xy$ are needed. To see independence, pair each quadrant with its opposite. On the even pair $1,xy$ the same-sign and mixed-sign rows have sign patterns $(+,+)$ and $(-,+)$. On $x,y$ the positive quadrant has equal positive entries, while the quadrant $x>0,y<0$ has opposite nonzero entries of equal magnitude by symmetry. Taking sums and differences of opposite rows proves rank four. So the pole-extended and analytic representation has exactly four coefficients. For a nonpolynomial check, $e^{\lambda P}$ has on each quadrant the $1$ period multiplied by $(1-\lambda)^{-2}$ for $|\lambda|<a$, by radial integration.

**Coupled complexified links and a puncture.** Take
$X=SL(2,\mathbb C)^2\times\mathbb C^*$ with invariant volume and

$$
 P=\big(z\,\operatorname{tr}(UV)+z^{-1}\operatorname{tr}(UV^{-1})
          +\operatorname{tr}U\operatorname{tr}V\big)/32,\qquad
 h=(3-\operatorname{tr}U)(3-\operatorname{tr}V).
$$

Use the matrix entries and $z,z^{-1}$ as ambient coordinates. Both factors of $h$ define smooth divisors, since a critical point of trace on $SL(2)$ is scalar and has trace $\pm2$. They cross transversally on distinct group factors. The action couples the links and has poles at the missing ends of the torus. The theorem applies to this noncompact variety and includes both holomorphic observables and individual drift poles. For the compact cycle $SU(2)^2\times S^1$, take the phase of the volume so its restriction is normalized Haar measure. There $h>0$ and $|P|\le1/4$, so the real part of its partition integral is positive.

The [finite checks](verify.py) integrate the four real quadrants, test the recurrences and a complex exponential, and check two SD identities on the compact gauge cycle. For the latter, $u=\operatorname{tr}U/2$ and $v=\operatorname{tr}V/2$ have independent semicircle laws on $[-1,1]$. This follows by identifying $SU(2)$ with the unit three-sphere. The two vector parts have independent uniform directions, hence their dot product $t$ is uniform on $[-1,1]$. Then $\operatorname{tr}(UV^{\pm1})=2(uv\mp R t)$ where $R=\sqrt{(1-u^2)(1-v^2)}$. The radial field $(1-u^2)\partial_u$ at fixed direction has divergence $-3u$ and is regular on the complex quadric: it sends the vector part to $-u$ times that part. The other field is $z\partial_z$. The tests cover a simple drift pole and a nonpolynomial numerator. They do not simulate a CL process.

## 6. Limits

The analytic class is specified by a growth condition in an affine embedding. There is no claim for arbitrary discontinuous linear functionals, arbitrary products of poles, non-SNC zero endpoints, or observables outside this class. A physical stationary measure with only power-law tails can fail (2). In such a case the analytic extension here cannot simply be applied. The theorem does not select the physical contour or show that integration by parts against a sampled measure is free of boundary terms. It gives the common-coefficient conclusion when the specified tests hold.
