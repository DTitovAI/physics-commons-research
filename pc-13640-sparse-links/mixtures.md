# Testing a representation by mixed links


A fourth positive coupling generally cannot be absorbed by a fixed positive mixture of sparse links in (1). This is a limitation of one representation, **not a counterexample to the original conjecture**.

Write the matrix as $((a,c),(d,b))$, and multiply all four entries by a common variable $t$. With both internal cosines fixed put
$$
 S=a^2+b^2+c^2+d^2+2(ad+bc)x+2(ac+bd)y+2(ab+cd)xy,\qquad
 D=(ab-cd)^2(1-x^2)(1-y^2).
$$
The orientation integral equals the Haar average of $\exp(t(\alpha O_{11}+\gamma O_{22}))$ on $SO(4)$ with $\alpha^2+\gamma^2=S$ and $\alpha^2\gamma^2=D$. Indeed the interaction matrix in ambient coordinates is $[u,v]C[u',v']^T$. Its two possible nonzero singular values obey these identities by trace and the Gram determinants. Both frames can be carried into singular directions by proper rotations because of the unused dimensions.

A direct fourth-order calculation suffices. The diagonal entries of $O$ have second and fourth moments $1/4,1/8$ and odd mixed terms vanish by a sign flip together with an unused direction. For a uniform first column $w$, the second coordinate of the next column has conditional second moment $(1-w_2^2)/3$. Thus $\mathbb E O_{11}^2 O_{22}^2=(1/4-1/24)/3=5/72$. The Taylor terms at degrees two and four are
$$
                   S/8,\qquad (S^2+4D/3)/192 .
$$
Let $R=ab+cd$. The coefficient of $t^2xy$ is $R/4$. That of $t^4x^2y^2$ is $(3R^2+(ab-cd)^2)/144$. For any sparse matrix the latter equals $R^2/36$. A fixed convex combination of sparse kernels would give at least $(\mathbb E R)^2/36$ by Jensen, whereas a dense matrix with positive entries gives strictly less for the same first coefficient. This excludes any finite convex mixture with matrices and probabilities independent of $t$ matching a neighborhood of zero. The same calculation applies whenever coefficient integration is justified. It does not exclude mixtures with extra factors, other kernels or other embeddings.

## Mixtures allowing both types and variable temperature

For a check beyond fourth order, represent a Haar rotation of four-space by left and inverse right multiplication by independent uniform unit quaternions $p,q$. This yields Haar measure by invariance under the two multiplications, which cover $SO(4)$ (left multiplication moves the unit to any point, conjugation gives all rotations fixing the unit). In the first two diagonal entries the corresponding bilinear expressions in $p,q$ have signs $(+,+,+,+)$ and $(+,+,-,-)$. Conditional on $p$ the squared length of the coefficient of $q$ is $S+2\alpha\gamma U$, where $U=2(p_0^2+p_1^2)-1$ is uniform on $[-1,1]$ by the uniform sphere law. Consequently the coefficient at order $2n$ is the uniform average of $(S+2\sqrt{D}U)^n/[4^n n!(n+1)!]$.

**Claim.** Fix $C=((a,c),(d,b))$ with strictly positive entries and $ab\ne cd$. On no sequence $t_j\downarrow0$ can its orientation kernel at scale $t_j$ agree, for every $x,y$, with a probability mixture of kernels at the same scale of nonnegative link matrices $C'$ of rank at most one or having a zero entry, with entries bounded uniformly in $j$. The matrices and weights may vary with $j$. The same holds for uniform errors $o(t_j^8)$. This concerns this representation alone. Even a successful mixture would need a further check of association to prove the covariance sign.

First consider a fixed mixture. At the four corners $x,y=\pm1$, $D=0$. The second and fourth coefficients show that each corner value of $S'$ has variance zero and equals its target value almost surely. By bilinearity this pins down $S'$ everywhere. At $x=y=0$ the fourth and eighth coefficients then fix the first and second moments of $(\det C')^2$, again forcing zero variance. But $R'=a'b'+c'd'$ is already fixed by $S'$, and the squared determinant of either type must be zero or $R^2$, whereas the target lies strictly between.

For varying mixtures pass to a weakly convergent subsequence of the measures on the compact allowed set. Write
$$
 P=ad+bc,\quad Q=ac+bd,\quad R=ab+cd,\quad H=(ab-cd)^2.
$$
The coefficient of $t^{2n}$, after multiplication by $4^n n!(n+1)!$, is
$$
 F_n=\sum_{i=0}^{\lfloor n/2\rfloor}\frac{\binom{n}{2i}}{2i+1} S^{n-2i}(4D)^i.
$$
Its individual degrees in $x,y$ are at most $n$. For $n=1,2,4$, any coefficient of degree $n$ in $x$ (with $y$ fixed) or of bidegree $(n,n)$ therefore agrees in expectation under the limiting measure with the target. Indeed extract the leading coefficient by interpolation at $n+1$ fixed points, in both variables for the bidegree claim. All lower orders vanish identically, uniformly bounded higher terms are $O(t^{2n+2})$ after extraction by the exponential series, and the hypothesized error vanishes after division by $t^{2n}$. This does not differentiate temperature-dependent weights.

At $y=\pm1$ use $F_1,F_2$ and $D=0$ to get zero variance and the prescribed value of $P'\pm R'$ from the leading coefficients. Thus $R'=R$ almost surely. The $(2,2)$ coefficient of $F_2$ is $4R^2+4H/3$ and the $(4,4)$ coefficient of $F_4$ is
$$
 16(R^4+2R^2 H+H^2/5).
$$
They successively force $\mathbb E H'=H$ and $\mathbb E (H')^2=H^2$. This gives the same contradiction, since the allowed set is closed. This proof leaves open other auxiliary factors, unbounded rescaled matrices and a direct sign proof for dense links.

## Reproducible checks

[check.py](check.py) tests two independent angular expansions through degree twelve and extracts leading coefficients by exact interpolation, including nonzero target determinants and both extreme cases. [Recorded output](checks.txt). The negative minor for separate parallel labels is only a warning about that auxiliary construction.
