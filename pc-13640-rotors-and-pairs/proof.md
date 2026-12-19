# A uniform low-temperature regime for O(4) on every fixed finite graph

**Claim.** Fix a finite vertex set, a nonnegative list $w$ of pair weights, and uniform spins on $S^3$. Put $J=K w$ in [PC-13640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13640). There is $K_0(w)<\infty$ such that at every $K\ge K_0(w)$,
$$
 {\rm Cov}(X^p,X^q)\ge0,\qquad
 X^p=\prod_{i<j}(s_i\cdot s_j)^{p_{ij}},
$$
simultaneously for every two lists of nonnegative integers. Pairs used in the observables can be absent from the interaction graph and can even cross its components. The graph and its positive weight ratios are fixed. We give a second, all-temperature, result for a structured family in [trees.md](trees.md).

## 1. Reduction to a dimension-dependent calculation

We use the proofs of [P, Sections 2–8](https://github.com/DTitovAI/physics-commons-research/blob/a44f824457c8467be46e746b9885847b9c061973/pc-10873-heisenberg-sign/proof.md) and [U, Parts I–IV](https://github.com/DTitovAI/physics-commons-research/blob/a44f824457c8467be46e746b9885847b9c061973/pc-10873-heisenberg-sign/uniform.md) of my [PC-10873 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3924) as part of the argument. These are proposed proofs, subject to review. This note specifies the generalization of their intermediate lemmas and gives the dimension-dependent calculations. Merely restricting a spin of higher dimension to a lower-dimensional subspace would not imply this result.

Use $m=3$ tangent coordinates. The calculation works for integer $m\ge2$. Write $t=K^{-1}$, $L$ for the weighted Laplacian and $G$ for its inverse with one vertex pinned, extended by zero at the pin. First take a connected graph. For a zero-sum source $a$, let $u=Ga$ modulo constants, and $D_a=\frac12|\sum_i a_i s_i|^2$. For a dipole $a=e_i-e_j$, $D_a=1-X_{ij}$. The delay tests of P §2 and their stability under adding nonnegative weights inside the terminal sets concern only scalar potentials. So do the block tests of P §7. We keep those tests unchanged.

## 2. Gaussian and first corrected coefficients

The chart $s_i=(\sqrt t\,x_i,\sqrt{1-t|x_i|^2})$ has area factor proportional to $(1-t|x_i|^2)^{-1/2}$ in every dimension. The scaled Gaussian has covariance $G$ in each independent tangent coordinate. The first correction of P (3) is still
$$
 V_1=\tfrac12\sum_i|x_i|^2-\tfrac18\sum_{ij}w_{ij}(|x_i|^2-|x_j|^2)^2 .
$$
All edge sums are unordered. In the local expansion of an invariant observable the leading nonconstant quadratic form is scalar in the tangent coordinates by orthogonal invariance. The subtraction by $D_a$ in P §3 works in the same way. After subtraction the next polynomial depends only on differences, by taking the leading term under the same small rotation translating the scaled coordinates. Polynomial degrees, parity under simultaneous reflection and the finite-order Laplace remainder argument do not involve the number of coordinates.

For leading quadratic defects indexed by $a,b$, the contraction in P (5) becomes $m(a^T G b)^2/2$, summed over the two source families. For $d_i=G_{ii}$, $R_{ij}=d_i+d_j-2G_{ij}$, Wick contraction gives
$$
 \mathbb E(|x_i|^2-|x_j|^2)^2
 =m(m+2)(d_i-d_j)^2+4m(d_i d_j-G_{ij}^2).
$$
Using $4(d_i d_j-G_{ij}^2)=2R_{ij}(d_i+d_j)-R_{ij}^2-(d_i-d_j)^2$ and $\sum_j w_{ij}R_{ij}=2-(Ld)_i$ off the pin gives the replacement for P (6),
$$
                 A_1=\mathbb E V_1
         =\tfrac m8\left(\sum w_{ij}R_{ij}^2-(m-1)d^TLd\right).
$$
If every transfer $a^TG b$ between the source families vanishes, the two sets of Gaussian differences are independent. Vary $L$ by $saa^T+rbb^T$. The two first inverse variations are $-uu^T,-vv^T$ for $v=Gb$ and the mixed one is zero. Explicit weight variations against the opposite variation vanish by constancy on the opposite source set. With $\delta$ the edge difference, the mixed derivative is
$$
 \tfrac m4\sum w_{ij}\left[(\delta u)^2(\delta v)^2-(m-1)\delta(u^2)\delta(v^2)\right].
$$
Shifts of either potential by a constant leave this expression invariant by the opposite constancy and zero source sums. Ground each on the opposite terminal set. Applying $L$ to $u^2$ gives the replacement for P (7),
$$
 \tfrac m4\sum w_{ij}(\delta u)^2
           \left[(\delta v)^2+(m-1)(v_i^2+v_j^2)\right].
$$
For ordinary dipoles these first two sign tests already occur in [Bo Chen's proof](https://github.com/bochencs/frontier-p64-on-griffiths2/blob/f8272110b30bd4b579c2c8b46c9aa0ce20e94dfc/Proof.md). The issue is what happens when both vanish. Since $m>1$, the same zero criterion as P §4 holds. Where one potential varies, the other vanishes at both endpoints. A common nonzero site would propagate both values throughout the graph. Thus the grounded nonzero sets are disjoint and nonadjacent.

## 3. Repeated cancellations

In the conditional elimination of P §5, write $U_0$ for the active interior, $B$ for its outer boundary and $H$ for harmonic extension of the scaled boundary values. For each active source $u$ supported in $U_0$, $a^TH=0$, so $H$ takes one value $h$ on the terminal set because the sources span its zero-sum space. The Gaussian fluctuation has the Dirichlet inverse in each coordinate. Conditional averaging of the next difference-only polynomial gives a constant since $H$ is constant on the terminals.

Write $R=a^Tu$. The direct quartic term of $D_a$ is $(\sum a_i |x_i|^2)^2/8$. Its boundary-dependent average is $R|h|^2/2$ from the variance of $2h\cdot\sum a_i x_i$. For the correction from $V_1$, apply $\frac12\sum_{\alpha=1}^m\partial_{u e_\alpha}^2$. The square of the first derivative of $\delta |x|^2$ yields $4|\delta(uH)|^2$ upon summing its boundary part. Its second derivative is $2\delta(u^2)$ in each of $m$ coordinates. Thus the two terms are
$$
 -\tfrac12\sum w_{ij}|\delta(uH)|^2
 -\tfrac m4\sum w_{ij}\delta(u^2)\delta(|H|^2).
$$
The first sum without its coefficient equals $\sum w_{ij}u_i u_j|\delta H|^2+R|h|^2$ by $Lu=a$. The second uses $(L|H|^2)_i=-\sum_j w_{ij}|H_i-H_j|^2$ in the interior. The replacement for P (8), adding the direct term and summing over the source family, is therefore
$$
 \tfrac12\sum_a\sum_{ij}w_{ij}
       \left[\tfrac m2(u_i^2+u_j^2)-u_i u_j\right]|H_i-H_j|^2.
$$
The bracket is at least $(m-1)(u_i^2+u_j^2)/2$. Every active edge has strictly positive total coefficient. Connectivity of the incident edges in P §5 is a scalar Dirichlet maximum-principle statement. Thus the kernel on boundary values consists precisely of constants, so the next source family spans the required space. This verifies the full induction step at any delay.

The delay induction, cumulant identity and the block projection argument of P §§5–7 now apply. In particular on connected graphs the covariance of two single pairs with finite delay $k$ starts at order $t^{2+k}$ with a positive coefficient. If no block is shared, independence follows by rotation invariance at the articulation points. These arguments also give stability of all lower mixed zeros under the indicated weight additions.

## 4. Uniformity over the exponents

Here are the modifications to U. In Part I the quadratic integral is a constant times
$$
             t^{m(|V|-1)/2}(\det L_{w+a})^{-m/2}
$$
with a grounded determinant. Thus $H_0=-(m/2)\log\det L_{w+a}$. The Gaussian energy has a fixed chi-square law with $m(|V|-1)$ degrees of freedom. The derivative bounds on the orthant and the Taylor remainder estimates there use only this law and the fixed baseline connectivity. For the omitted caps the single-site projection has density proportional to $(1-z^2)^{m/2-1}$. Its integral against $\exp[-h_e(1-|z|)/(2t)]$ is bounded by $C_m(t/h_e)^{m/2}$, by integration at the two endpoints. Applying this at leaves of a maximum-product spanning tree gives the same prefactor as the quadratic integral. This proves U (U2)–(U3) with these replacements, even for odd and unbounded powers.

For linear insertions the mixed derivatives at the first possible order are nonnegative throughout each support face and strictly positive at the origin for each pair attaining that order, by Sections 2–3 and the stable tests. The differential substitution U (U5) uses only $(-t\partial_{u_e})^r$ inserting $(1-X_e)^r$. It factors by color on the lower orders where the log coefficients separate. It therefore leaves the first mixed increment unchanged. The anchored differences and grouping of small coordinates in U Part III use only this property, bounded derivatives and finitely many delays, all just verified. They give U (U1) with a graph-dependent positive constant. In particular the log moment ratio is bounded below by
$$
     c\sum_{k(e,f)<\infty} t^{k(e,f)}\min(1,tp_e)\min(1,tq_f).
$$
When this sum vanishes one uses independence. This step avoids choosing a different threshold for each monomial.

## 5. Disconnected interactions

In P §8 the heat generator on a product of $r$ linear forms at a vertex of $S^m$ has diagonal coefficient $-r(r+m-1)$ and contraction coefficient two per unordered pair. This follows from the Euclidean Laplacian in polar coordinates. The positivity and strict mixed-cycle argument there, using [Herbst](https://arxiv.org/abs/2209.11850), is unchanged. The parity and splitting arguments use only component inversion, rotation invariance, positive spherical contractions and Section 4. Pairings of $2k$ coordinate indices carry positive weight $1/[(m+1)(m+3)\cdots(m+2k-1)]$.

There is an additional normalization in U Part IV. Keep its notation. In a putative negative sequence with $K\to\infty$ pass to a subsequence with fixed supports and parities, each exponent either fixed or diverging. The physical components have even degree in each color in the remaining mixed-cycle case. Write $A,B$ for diverging exponents, $a,b$ for fixed ones, $r(A)$ for incidence rank between physical components, $T$ for the product of tree sums on the original vertices, and $M(a|A)$ for the independent-spin moment after contracting $A$ between components. Then
$$
 \mathbb E_J X^{A+a}\sim
  \omega^{r(A)}\left(\frac{T(J)}{T(J+A)}\right)^{m/2}M(a|A),
 \qquad \omega=\frac{2(2\pi)^{m/2}}{|S^m|}.
$$
Indeed each new independent alignment costs a Gaussian factor $(2\pi)^{m/2}/|S^m|$ and permits two signs, with the same contribution by even parity. In the cap calculation of U Part IV, raising the leaf bound and determinant factors to $m/2$ as above preserves the uniform tail comparison even when exponents grow on different scales. The fixed residual polynomial is bounded and evaluated on the limiting roots. For $m=3$, $\omega=2^{3/2}/\sqrt{\pi}$.

Consequently in U (U8) the tree ratio is raised to $m/2$ and there is a multiplier $\omega^{-d}$ for $d=r(A)+r(B)-r(A+B)$. If $d>0$, divergence of the tree ratio dominates this constant since the residual moments are fixed and positive. For $d=0$ the constant cancels, the Schur-complement determinant inequality gives a factor at least one, and the strict rank-drop or remaining mixed-cycle argument gives a fixed factor strictly greater than one. Both exclude a negative sequence. With no physical edges the independent-spin result applies directly. This completes the dimension extension. No claim is made about uniformity as a positive edge weight tends to zero relative to others.
