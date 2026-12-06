# A cut construction for reflection anomalies on infinite spin chains

Denis Titov · [Physics Commons PC-5363](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5363) · [References and reproduction](README.md)

## 1. Statement

Write $\mathcal A=\bigotimes_{i\in\mathbb Z}M_{d_i}$ for the quasi-local algebra, with each $d_i$ finite. Let a finite group $G$ act by complex-linear *-automorphisms $\alpha_g$. For each $g$, supports move by at most a bounded thickening of their image under either the identity or a site or bond reflection. Let $\epsilon_g=+1,-1$ respectively, a homomorphism. There is no assumption of a homomorphic section of $G\to\mathrm{im}(\epsilon)$, a bare permutation implementing a lift of reflection, or an on-site internal action.

**Theorem.** The action determines a class
$$
\mathfrak a(\alpha)\in H^3(G,U(1)_\epsilon),\qquad g\cdot z=z^{\epsilon_g}.
$$
It is independent of the cut and the ancillary matrix factors used below. It vanishes for every action admitting an invariant pure split state. Consequently a nonzero class rules out both invariant states requested in PC-5363, including the locally unique gapped case for the stated bounded-body interaction with exponent $\alpha>2$. For commuting site reflection and on-site internal symmetry $K$, vanishing requires divisibility by two of the central site's class in $H^2(K,U(1))$.

The conclusion is one-way. No completeness of the obstruction is needed. The spatial twist and the cohomology target already occur in [Yao–Kobayashi, Eqs. (4), (11)](https://arxiv.org/abs/2611.15857). The point here is to work at one cut of the infinite observable algebra, allow general reflection lifts, and prove vanishing in **every pure split representation**. In particular, no exact finite-depth representation of a state or symmetric gapped path is required. We do not assume an identification of cocycle representatives with that paper.

## 2. Balancing the cut

Write $A_L,A_R$ for the two half-chain algebras, initially at an arbitrary cut. Use $gs$ for the permutation of $s=L,R$ specified by $\epsilon_g$. A left-like factor contains the entire far left tail and is contained in that tail times a finite window. Right-like factors are defined likewise. We only use factors of the following concrete form, for a common far tail $T$ and a matrix algebra $B$ in the window,
$$
P=T\otimes B.
$$
In fact any intermediate algebra $T\subset P\subset T\otimes M_D$ of this type with trivial center has this form. Average over unitaries of increasing finite subintervals exhausting $T$. The averages converge in norm on each element to the tail trace slice, by local approximation. Applied to $t x$ with $x\in P,\ t\in T$, they give elements of $P\cap M_D$. These slices span all window coefficients of $x$ because the trace is faithful and the window is finite dimensional. This proves factorization, and the center condition makes the window algebra a full matrix algebra abstractly. Multiplicity in $M_D$ is allowed.

For two factors of the same type define
$$
[P:Q]=d(B_P)/d(B_Q),\qquad d(M_n)=n.
$$
This is a ratio of matrix sizes, also when neither factor contains the other. Shrinking the common tail multiplies both sizes by the same number. Ratios multiply along triples. Passing to relative commutants in the full chain inverts the ratio, since complementary sizes multiply to the window size. Both locality of $\alpha_g$ and locality of its inverse ensure the required tail inclusions for images. Ratios are preserved under simultaneous transport, also for a reflection. Indeed if $P=T\otimes B_P$, the image of $T$ contains a new common deep tail $T'$. Its own finite factor over $T'$ multiplies the size of $\alpha_g(B_P)$ and likewise for $Q$. These are commuting matrix factors and their product is their tensor product.

Set $r_g=[\alpha_g(A_L):A_{gL}]$. The corresponding right ratio is $1/r_g$. Inserting $\alpha_g(A_{hL})$ as the middle factor gives
$$
r_{gh}=r_h r_g^{\epsilon_h}.
$$
On $\ker\epsilon$ all ratios are one by finiteness and positivity. Thus all reversing elements have a single ratio $r$. If there are any, tensor on two finite, pointwise fixed matrix algebras near the cut, of sizes $a$ on the left and $b$ on the right, with $a/b=1/r$. For a reversing element the ratio becomes $ra/b=1$. Preserving ratios remain one. From now on use the extended action and half algebras.

For each $g$ the two factors $\alpha_g(A_L)$ and $A_{gL}$ now have the same window size **and** multiplicity. Their matrix units are unitarily conjugate inside the window. Thus choose local unitaries $w_g$, $w_e=1$, such that
$$
\beta_g=\mathrm{Ad}(w_g)\alpha_g,\qquad \beta_g(A_s)=A_{gs}.
$$
The second side follows by taking commutants. All windows can be chosen finite simultaneously.

## 3. A twisted three-cocycle

The local unitary
$$
u(g,h)=w_g\alpha_g(w_h)w_{gh}^*
$$
obeys $\beta_g\beta_h=\mathrm{Ad}(u(g,h))\beta_{gh}$ and the **exact** identity
$$
\beta_g(u(h,k))u(g,hk)=u(g,h)u(gh,k).
$$
It normalizes the two half algebras individually. In a window containing its support it normalizes each side's full matrix algebra, so is a product $u_L(g,h)u_R(g,h)$. This follows by implementing its action on one matrix factor and putting the remainder in its commutant. Choose normalized factors with product exactly $u$. Their ambiguity is a pair of opposite phases.

Define $F_s(g,h,k)$ by
$$
\beta_g(u_{g^{-1}s}(h,k))u_s(g,hk)
=F_s(g,h,k)u_s(g,h)u_s(gh,k).
\tag{1}
$$
The product identity makes both discrepancies scalars with $F_LF_R=1$. Write $F=F_R$. In particular the action on a discrepancy swaps opposite phases for a reflection even though the original automorphisms are complex-linear.

For clarity, expand
$\beta_g(\beta_h(u(k,l))u(h,kl))u(g,hkl)$
with each factor taken on the side ending at $s$. Using (1) inside first and twice outside gives the multiplier
$F_{g^{-1}s}(h,k,l)F_s(g,hk,l)F_s(g,h,k)$
of $u_s(g,h)u_s(gh,k)u_s(ghk,l)$. Using $\beta_g\beta_h=\mathrm{Ad}(u(g,h))\beta_{gh}$ first gives $F_s(g,h,kl)F_s(gh,k,l)$. This is precisely the twisted cocycle identity.

Replacing $u_R$ by $z u_R$ and $u_L$ by $z^{-1}u_L$ multiplies $F$ by
$$
(\delta_\epsilon z)(g,h,k)=
\frac{z(h,k)^{\epsilon_g}z(g,hk)}{z(gh,k)z(g,h)}.
$$
Replacing $w_g$ by another allowed choice gives $w'_g=v_gw_g$ with $v_g=v_{g,L}v_{g,R}$ by the same normalizer argument. Take
$$
u'_s(g,h)=v_{g,s}\beta_g(v_{h,g^{-1}s})u_s(g,h)v_{gh,s}^*.
$$
In (1) the inner conjugation by $u_s(g,h)$ from the two successive $\beta$'s cancels, leaving the original phase. Hence $[F]$ is defined for the balanced cut.

### Changing the cut and the padding

Adding equal fixed matrix factors to the two sides preserves the class by extending the old $w$ and $u$ with identities and **swapping the two new factors in $w_g$ precisely for reversing $g$**. Those swaps compose exactly and commute with the old factors.

Consider two balanced choices over original cuts $A$ and $B$. Put $t=[B_L:A_L]$ before padding. For a reflection their original ratios obey $r_B=t^2r_A$, by comparing both the source and the opposite target. If the respective pad sizes are $(a,b)$ and $(a',b')$, then $ab/(a'b')$ is a rational square, since $ab=b^2/r_A$ and $a'b'=b'^2/r_B$. By the preceding equal enlargements the total dimensions can therefore be made equal. Identify the trivial ancillary systems. In the common extension the new left ratio $t'$ between the two cuts satisfies $(t')^2=1$ by balance, so $t'=1$. If there are no reversing elements, first equalize total ancillary dimensions by putting arbitrary additional fixed factors on either side. Then make the left ratio one by adding the same total size to both systems, split as $(m,n)$ and $(n,m)$ with $m/n$ equal to the previous ratio (second left relative to first left), so the multiplier $n/m$ cancels it. Here “adding” always means tensoring, and in the preserving case no swap is required.

The two extended cuts are now conjugate by a local unitary $v$. With $w'_g=v w_g\alpha_g(v^*)$ the new $\beta$'s are conjugated by $\mathrm{Ad}(v)$ and $u'_s=v u_s v^*$. This proves independence. In particular one may calculate with the smallest convenient padding.

## 4. Vanishing in a split state

For a pure split state the GNS space factors into $\mathcal H_L\otimes\mathcal H_R$, with the half-chain von Neumann algebras the two full type I factors. Adding fixed finite systems in a pure product state preserves invariance and splitting. Let $U_g$ be the canonical unitaries on the invariant GNS representation, defined on cyclic vectors by $U_g\pi(x)\Omega=\pi(\alpha_g x)\Omega$. They obey the group law exactly.

Put $V_g=\pi(w_g)U_g$. It permutes the two type I factors, hence factors into maps $V_{g,s}:\mathcal H_{g^{-1}s}\to\mathcal H_s$ with the input legs routed in that order. Indeed a normal isomorphism between full operator algebras is spatial, and once both factors are implemented the remainder is scalar. Absorb it in one map to ensure exact equality. Since $V_g V_h=\pi(u(g,h))V_{gh}$, the operators
$$
D_s(g,h)=V_{g,s}V_{h,g^{-1}s}V_{gh,s}^*
$$
differ from $\pi(u_s(g,h))$ only by opposite phases. Direct cancellation of Hilbert-space maps shows (1) for $D_s$ with multiplier one. Thus $F$ is a twisted coboundary.

For a finite-time uniformly almost-local evolution of a pure product state, delete the generator terms crossing the cut. The deleted interaction has integrable norm on that time interval, by summing the uniform rapidly decaying interaction tails over distances to the cut. Equivalently, for a uniformly almost-local sum of centered generators, telescope each by conditional expectations on increasing balls and sum the $O(r+1)$ balls of radius $r$ meeting the cut. The decoupled evolution preserves the two sides. Its interaction picture for the omitted part is a norm-convergent unitary Dyson series in $\mathcal A$. The resulting state is a product of pure half states up to an inner automorphism and is pure split. This proves the short-range-entangled assertion.

## 5. A direct split argument for the local gap

The gap-to-split implication in the customary bounded-spin setting also follows from [Liu–Yi–Zhou–Zou](https://arxiv.org/abs/2405.14929), Theorem A.7 and Corollary F.1. Here is an independent route that uses norm summability across a single cut and needs no uniform bound on the site dimensions.

Let $k$ bound the body order and let $J=\sup_i\sum_{X\ni i}\|h_X\|<\infty$. Write $\delta A=\sum_X[h_X,A]$, so the dynamics has derivative $i\delta$. For the cut between $-1$ and $0$, a crossing term of diameter $r$ touches a left site among $-r,\ldots,-1$. Hence
$$
V=\sum_{X\ \mathrm{crossing}}h_X\in\mathcal A,\qquad
\|V\|\le C\sum_{r\ge1}r(1+r)^{-\alpha}<\infty.
$$

**From local observables to the GNS gap.** Here are details to specify the domain. For $A$ supported on $s$ sites the absolute sum of norms in its $n$-fold commutator expansion is bounded by
$$
\|A\|(2J)^n\prod_{j=0}^{n-1}(s+j k).
$$
At each step the next set must meet the current union and adds at most $k$ sites. Finite-box dynamics therefore converges in norm on local elements for sufficiently small times by the power series and absolute convergence, with radius bounded below independently of $s$. Isometry, density and composition extend the dynamics to all times. For fixed $n$, the finite-box commutator sums converge also in the graph norm of the generator, since applying one more full commutator has the same summable majorant at order $n+1$. This statement uses first the derivative on local elements and then closedness.

Let $\varphi$ be the ground state with the stated local gap. Testing ground-state positivity on $1+zA$ for small complex $z$ gives $\varphi(\delta A)=0$. The graph approximation and series just described give invariance, so the GNS implementing group $e^{itH}$ fixes $\Omega$ and $H\pi(A)\Omega=\pi(\delta A)\Omega$. Local GNS vectors are a core. In detail, their graph closure contains all $H^n\pi(A)\Omega$ by the same truncations. The group orbit of each local vector is graph-analytic on the real line, and belongs to this closure near zero by its power series. Applying continuous graph functionals annihilating the closure and using analytic continuation proves the inclusion for all times. Smooth compactly supported time smears of local vectors are a core, by approximation of any vector before smearing and a smooth approximate identity on the generator domain. This proves the assertion. Centering $A$ in the local gap now yields
$$
H\ge\gamma(1-P_\Omega),\qquad P_\Omega=|\Omega\rangle\langle\Omega|.
$$

**Purity.** Use the [Borchers–Arveson theorem, Neeb–Russo, Theorem 2.1](https://doi.org/10.1007/s00208-022-02531-4). A positive-energy group preserving a von Neumann algebra factors into commuting positive-energy groups in that algebra and its commutant. Apply this to $\pi(\mathcal A)''$. Both groups fix $\Omega$ by positivity and the joint spectral theorem. The commutant group is therefore the identity by cyclicity. Every commutant operator takes $\Omega$ to a zero-energy vector, hence to a multiple of $\Omega$. Cyclicity makes the commutant scalar. In particular $M=\pi(A_L)''$ is a factor, since its center commutes also with $\pi(A_R)$.

**Removing the boundary.** Let $H_0=H-\pi(V)+\|V\|$. It is nonnegative, and its group preserves $M$ because it implements the dynamics with all crossing terms removed. Indeed the finite-box interaction-picture expansion for the bounded subtraction converges in norm on finite time intervals by $\|V_{\rm box}-V\|\to0$ and convergence of the original dynamics. Each decoupled box evolves the halves separately. Apply Borchers–Arveson to $H_0$ and $M$ to get
$$
H_0=K+K',\qquad K,K'\ge0
$$
with commuting spectral measures in $M,M'$ respectively. Thus $e^{-tH_0}\in\mathcal C=C^*(M,M')$ for $t>0$. Also $\pi(V)-\|V\|\in\mathcal C$. The bounded-perturbation heat-semigroup expansion gives $e^{-tH}\in\mathcal C$. Indeed the $n$th integral of products of heat factors and the perturbation is norm continuous in the open time simplex, bounded by the $n$th power of the perturbation norm, and its integral norm is at most that bound times $t^n/n!$. Faces have measure zero. By the gap, $P_\Omega=\lim_{t\to\infty}e^{-tH}$ in norm, so $\mathcal C$ contains a rank-one projection.

**Why this forces splitting.** The finite local matrix algebras generate $M$ weakly on a separable Hilbert space. For such an approximately finite-dimensional factor, multiplication is an isometric isomorphism
$$
M\otimes_{\min} M'\ \longrightarrow\ \mathcal C.
$$
For the precise facts see [Blackadar](https://www.bruceblackadar.com/Mathematics/Cycr.pdf), IV.2.6.2, IV.2.4.2, IV.2.3.5 and II.9.5. Semidiscreteness gives the upper norm bound. Algebraic injectivity for a factor makes the multiplication norm a C*-norm, so it dominates the minimal norm. We have not assumed that the right half is the full commutant.

The preimage $p$ of $P_\Omega$ is a nonzero minimal projection. Its compression of the spatial von Neumann product $M\bar\otimes M'$ is still scalar by weak density. That product is a factor (slice its center in both legs), hence is abstractly $B(\mathcal K)$ by the existence of $p$. To see directly that $M$ is type I, take the normal conditional expectation onto $M\otimes 1$ given by a normal state on the second leg. Some rank-one projection $q=|\xi\rangle\langle\xi|$ in $B(\mathcal K)$ has nonzero expectation. Choose a nonzero spectral projection $e$ of $E(q)$ above some $c>0$. For each nonzero projection $f\le e$ in the first factor,
$$
c f\le E(f q f)\le\|f\xi\|^2 f.
$$
There can be at most $1/c$ mutually orthogonal such projections. Thus the first factor contains a minimal projection. As $M$ is type I, write it as $B(\mathcal H_L)\otimes1$. The commuting right half acts on the other leg and must generate all of $B(\mathcal H_R)$ there by irreducibility. This proves splitting and finishes the gapped assertion.

## 6. Test at a fixed site

Take $G=K\times\langle r\rangle$ with $r$ a commuting involutive reflection about site $0$, and let the internal symmetry be on site. Write $v_g v_h=c(g,h)v_{gh}$ at site zero for $g,h\in K$. Put site zero on the right and an inert copy of it on the left. The correcting $w$ is the swap $S$ of these two factors for reversing elements and the identity otherwise. In the ordinary mirror action the reflection fixes site zero pointwise. A local on-site conjugation at that site is allowed as well.

If the second argument is preserving, $u=1$. For $g\in K$ and any reversing $a$,
$$
u(g,a)=v_{g,L}^* v_{g,R}
$$
by conjugating the swap. Choose these displayed factors and take the identities when $u=1$ for a preserving second argument. Other pairs can be factored arbitrarily. For $g,h\in K$, (1) now gives
$$
F(g,h,r)=c(g,h),\qquad F(r,g,h)=F(g,r,h)=1,\qquad F|_{K^3}=1.
$$
In particular the first phase comes from $v_g v_h v_g^*v_g=c(g,h)v_{gh}$. If $F=\delta_\epsilon z$, then $z|_{K^2}$ is an ordinary two-cocycle. With $b(g)=z(g,r)/z(r,g)$, cancellation yields
$$
c(g,h)=\frac{F(g,h,r)F(r,g,h)}{F(g,r,h)}
=\frac{b(g)b(h)}{b(gh)}z(g,h)^{-2}.
$$
Thus $[c]\in2H^2(K,U(1))$, exactly the necessary divisibility in [Ogata–Tachikawa–Tasaki, Theorem 5](https://arxiv.org/abs/2004.06458) for linear automorphisms. With two commuting order-two generators acting by Pauli $X,Z$ at the fixed site, the projective commutator is $-1$. A square of any multiplier on this group has commutator $+1$ since the commutator bicharacter takes values in $\{\pm1\}$. The new class is then nonzero. For a bare bond reflection with a matching on-site action, both halves already match and $w=1$ gives the trivial class.

## 7. Scope

The theorem concerns the infinite-chain local-gap definition, strict bounded-enlargement symmetries, and arbitrary finite groups. It requires neither translation invariance nor a global ground-state uniqueness assumption across disjoint sectors. It makes no claim about symmetry actions with spatial tails, classification of anomaly-free phases, or a finite-ring gap rate. The [finite tests](verify.py) check the phase and cut conventions. The infinite-volume proof is above.

## Appendix. Conjugate-linear internal symmetries

This extension also covers the time-reversal version of the fixed-site test. Give the action a second sign $\tau_g$, equal to $-1$ for conjugate-linear *-automorphisms and $+1$ otherwise. On each ancillary matrix factor use entrywise conjugation for $\tau_g=-1$, identity otherwise, in a fixed basis. This means the tensor product of maps of the **same** semilinearity. Choose real product vectors for the ancillary states and real basis identifications when equalizing ancillary sizes. The swaps are real. The size proof is unchanged, and the inner adjustments still compare maps of the same semilinearity. On the opposite pair of phases the action on the right component is now $z\mapsto z^{\epsilon_g\tau_g}$. Accordingly (1) represents a class in $H^3(G,U(1)_{\epsilon\tau})$.

Invariance means $\varphi(\alpha_g x)=\overline{\varphi(x)}$ for conjugate-linear elements. The canonical GNS implementers are then antiunitary for these elements. The same factorization follows by first removing product-basis complex conjugation. In particular both leg maps are antiunitary in that case, and multiplying either by a phase transports it under the next leg map with the stated sign. The operators $D_s$ remain linear and their associative product gives the same vanishing proof.

Take a linear mirror $r$ commuting with the internal group. Write the central on-site implementer as $v_g\mathsf K^{(1-\tau_g)/2}$ for unitary matrix part $v_g$ and basis conjugation $\mathsf K$. The swap calculation still uses $v_{g,L}^*v_{g,R}$ because the swap is real. The first phase in Section 6 becomes the multiplier of $v_g\mathsf K^{(1-\tau_g)/2}v_h\mathsf K^{-(1-\tau_g)/2}$ relative to $v_{gh}$. The same three-term ratio gives $b(g)b(h)^{\tau_g}b(gh)^{-1}z(g,h)^{-2}$, now in twisted degree two. A Kramers doublet at the fixed site has $c(T,T)=-1$ for time reversal of order two on observables. Normalized twisted cocycles on this group have $z(T,T)=\pm1$ by the triple $(T,T,T)$, and normalized coboundaries at $(T,T)$ equal one. The obstruction therefore detects this case too.
