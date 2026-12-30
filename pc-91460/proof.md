# Balanced spectral rounding for nearly uniform perfect pulse transfer

Denis Titov · PC-91460 · partial result

## 1. Estimate

For every $n\ge2$ and $0<\delta\le 1/2$, the free, mirror-symmetric chain in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14268) satisfies

$$
 T_n(\delta)\le C\frac{n}{\sqrt\delta}
 \left(\frac1\delta+\sqrt{\frac{1+\log n}{\delta}}\right) . \tag{1}
$$

Throughout, $C$ denotes possibly different absolute constants. For fixed tolerance this gives exact transfer in $O_\delta(n\sqrt{1+\log n})$ time. Whether the square root of the logarithm can be dropped is open here.

The reference chain, parity of the target grid and inverse weights come from [Zhang and Cui, §§1–3, version a2d6df3](https://github.com/DelicateNorman/spring-pulse-transfer/blob/a2d6df37a06106d96876ece92f2498ca69efef0b/proof.pdf), who obtained $O_\delta(n\log^2 n)$. Their §4 uses a low-rank Sylvester estimate. We use its elementary rational-transform idea also for **differences** of two projections. Our steps are to freeze one reflection class at a time, round *cumulative* sums, and use cancellation in the entire first variation simultaneously over all spatial cuts. Only the quadratic remainder pays the logarithm. For background on the transfer condition see [Vaia](https://arxiv.org/abs/2008.01685).

## 2. Coordinates and reference

Use $N=2n-1$ nodes $\xi_{-i}=-\xi_i$, $\xi_0=0$, $\xi_i=x_i$ for $1\le i<n$, in increasing order. Let $P$ be their monic polynomial and $w_i=1/|P'(\xi_i)|$. Orthonormal polynomials with positive leading coefficients give a real orthogonal matrix $U$ with row $p$ the values of the degree-$p$ polynomial multiplied by $\sqrt{w_i}$. Multiplication by the variable gives $J=U\operatorname{diag}(\xi)U^T$, a zero-diagonal Jacobi matrix with positive edges $b_l$, $1\le l<N$. Its last row of eigenvector components is its first times
$\sigma_i=(-1)^{n-1-i}$, by interpolation of polynomials up to degree $N-2$. Hence $J$ commutes with reflection, since the spectral weights at either end determine the Jacobi matrix by Gram–Schmidt. These are also the reflection signs of the eigenvectors. Conversely the same interpolation identity, or the corner cofactor of the resolvent, gives these weights up to scale for any such reflected Jacobi matrix.

Set $m_1=1$, $k_j=m_j b_{2j-1}^2$, $m_{j+1}=k_j/b_{2j}^2$. Reflection pairs edges of opposite parity, so $m_n=1$ and both parameter lists are reflected. On odd sites (numbering sites from 1), $J^2$ conjugated by alternating signs equals the mass-normalized dynamical matrix. Its frequencies are $x_0,\ldots,x_{n-1}$, with reflection signs $(-1)^i$ after conjugation. Thus $Rx_i\in i+2\mathbb Z$ gives reflected velocity at $\pi R$ and zero displacement in all positive-frequency modes. The remaining mode is common translation.

As in Zhang and Cui, take
$$
 r=8n/\sqrt\delta,\qquad d=r+N/2,\qquad b_l^2=1-(l-N/2)^2/d^2 .
$$
We use $d$ also in comparing perturbed chains. Here $1-\delta/64\le b_l^2\le1$, so the total variation of $\log b_l^2$ is at most $-2\log(1-\delta/64)$. The recursion bounds both absolute log parameters by $\delta/16$. The spectral radius is at most 2 and the gaps exceed $2/d$. To see the last assertion, put $A=dJ$, $X_{ll}=l-(N+1)/2$ in site numbering. Direct multiplication gives
$$
 [A,[A,X]]=4X+2r(r+N)(e_Ne_N^T-e_1e_1^T).
$$
In adjacent eigenvectors of $A$ the endpoint term is nonzero since their reflection signs are opposite and their first components nonzero. No adjacent gap of $A$ equals 2. As $r\to\infty$ at fixed $N$, $A/r$ tends to the unit path with simple spectrum. Continuity for $r>0$ proves the claim.

## 3. Freeze half the nodes

Write $Z=\{i:\sigma_i=1\}$, $Y=\{i:\sigma_i=-1\}$, of sizes $n,n-1$. Both are symmetric under $i\mapsto-i$. In each of two stages move the nonzero nodes of one class, first $Y$, then $Z$, leaving the other class $F$ fixed. The zero node stays at zero in either class.

The interpolation identity $\sum_i\sigma_i w_i f(\xi_i)=0$ for $\deg f\le 2n-3$ means that on polynomials of degrees at most $n-2$ the inner product is computed exactly using *only* $F$ with weights $2w_i$. Denote by $h_p$ the log squared norm of the monic polynomial of degree $p$ after orthogonalization. The log of parameter $l$ ($m_{j+1}$ at $l=2j$ and $k_{j+1}$ at $l=2j+1$) equals
$$
 h_0-2\sum_{p<l}(-1)^p h_p-(-1)^l h_l . \tag{2}
$$
This follows by telescoping $\log b_l^2=h_l-h_{l-1}$. It suffices to control $l\le n-2$ and treat the middle $l=n-1$ separately.

On a fixed symmetric support let $\Pi_k$ be the Euclidean projection onto evaluations of degrees $<k$ multiplied by square root weights. Use $0\le k\le n-1$ and write $S$ for the permutation $i\mapsto-i$. For a symmetric log weight increment $g$, along weights $2w_i\exp(t g_i)$,
$$
 \frac{d}{dt}\sum_{p<k}(-1)^p h_p
   =\operatorname{tr}(\operatorname{diag}(g)\Pi_k(t)S). \tag{3}
$$
Indeed the derivative of the monic polynomial itself has lower degree, and the degree-$p$ evaluation vector has sign $(-1)^p$ under $S$. Each individual $h_p$ varies by at most $\|g\|_\infty$ on $0\le t\le1$.

## 4. Rounding and the fixed weights

Take $\eta=d/R$ less than a sufficiently small absolute constant. In each moving class list the positive indices $i_1<\cdots<i_m$. Round
$$
 H_j=\sum_{a=1}^j(Rx_{i_a}-i_a)/2
$$
to one of its two nearest bracketing integers $K_j$ with mean $H_j$, independently over prefixes and classes. Set $K_0=H_0=0$. With $e_j=K_j-H_j$ the new positive frequency is
$$
 (i_j+2(K_j-K_{j-1}))/R=x_{i_j}+\Delta_{i_j},
 \qquad\Delta_{i_j}=2(e_j-e_{j-1})/R .
$$
Extend oddly to negative indices. Every consecutive sum of displacements in a moving class is bounded by $8/R$, and each displacement by $4/R$. All gaps remain at least $1/d$, with nodes in $[-3,3]$.

At a fixed index $i$ the log change of the weight is
$$
 g_i=-\sum_{j\ {\rm moving}}\log(1-\Delta_j/(\xi_i^{\rm current}-\xi_j))
     =L_i+O(\eta^2),\quad
 L_i=\sum_{j\ {\rm moving}}\frac{\Delta_j}{\xi_i-\xi_j}, \tag{4}
$$
where unmarked nodes on the right are the original ones. The moving nodes are still original when their stage begins. The uniform remainder follows from the displacement bounds, separation, and $\sum_{q\ge1} q^{-2}<\infty$, also when the fixed nodes have already moved. Partial summation separately on either side of $i$ gives $\|L\|_\infty\le C\eta$ by monotonicity of the kernel. In particular $\|g\|_\infty\le C\eta$ for **every** choice of the roundings.

One useful additional fact is that, writing $L_i=\sum_a A_{ia}e_a$, we have
$$
 \sum_a |A_{ia}|\le C\eta,\qquad
 \sum_{i\in B}|A_{ia}|\le C\eta\log(2+|B|) . \tag{5}
$$
For the first bound the same partial summation works for any $|e_a|\le1$. Each column combines at most four kernels, for two consecutive positive nodes and their negatives. Over any $|B|$ fixed sites the reciprocal distances to one node sum to at most $C d\log(2+|B|)$ by separation.
## 5. Passing through the first stage

For the second stage we need the projection on $Y$ with nodes and weights after stage one. For every $k\le n-1$ it differs in operator norm from the original projection on $Y$ by $O(\eta)$.

Here is a proof which avoids any assumption about conditioning of monomial bases. On $Z$ square-root weighted evaluations with weights $2w_i$ of the full-system orthonormal polynomials of degrees $0,\ldots,n-2$ form an orthonormal list. The middle row of $U$, degree $n-1$, vanishes on $Y$ by reflection. Its restriction to $Z$ with the **original** square root weights completes that list to an orthonormal basis, by orthogonality of $U$. On $Y$ the first $n-1$ polynomials with doubled weights give an orthonormal basis. Consequently the Lagrange evaluation map $T$ from $Z$ to $Y$ for degrees $\le n-1$, with doubled weights on both, has orthonormal rows. It carries the $k$-dimensional polynomial subspace on $Z$ isometrically onto the one on $Y$ for $k\le n-1$.

Use $z_j$ for fixed $Z$ nodes and $y_i$ for $Y$ nodes here, and let $Q(z)=\prod_{j\in Z}(z-z_j)$. Then
$$
 T_{ij}=\sqrt{w_i/w_j}\frac{Q(y_i)}{(y_i-z_j)Q'(z_j)} .
$$
Upon moving $Y$, all changes except the Cauchy denominator are row and column factors. The column factors are $1+O(\eta)$ by (4). With row factors omitted the denominator alone changes each entry by at most $C\eta |T_{ij}|/|i-j|$ in original signed indices. Its absolute row and column sums are $O(\eta)$ by Cauchy–Schwarz, orthonormal rows and column norms at most 1. Thus the operator change before row factors is $O(\eta)$. The row factors are positive by interlacing and must normalize rows, so each is $1+O(\eta)$ as well. This proves $\|T'-T\|\le C\eta$.

A subspace multiplied by a diagonal $I+O(\eta)$ in operator norm has its projection changed by $O(\eta)$, since each unit vector has distance $O(\eta)$ to the other subspace in both directions, using the inverse too. Apply this on $Z$ and transport the projection via $T\Pi_k^Z T^T$ to prove the assertion. The same diagonal observation shows that throughout each weight interpolation in (3), the projection differs in operator norm by $O(\eta)$ from the **original** projection for that class.

## 6. Trace control for a pair of projections

Write $\|\cdot\|_*$ for trace norm. For $B=(\Pi_k)_{+,-}$, ordering negative indices by absolute value, we have
$$
 \|B\|_*\le C M,\qquad
 \|B-B_0\|_*\le C\eta M,\qquad M=1+\log(2+d), \tag{6}
$$
where subscript 0 denotes the original projection. In fact one can take $M=1+\log n$ as explained below for the reference at hand. The following proof works for all weights on the interpolations.

Multiplication by the node coordinate maps polynomials of degrees $<k$ into degrees $\le k$. Its commutator with $\Pi_k$ therefore has rank at most two by symmetry. In the indicated block, $X B+B X$ has rank at most two for $X$ the positive diagonal of nodes. Thus for $D_s=(X-sI)(X+sI)^{-1}$,
$$
 B-D_s B D_s=2s(X+sI)^{-1}(XB+BX)(X+sI)^{-1}
$$
has rank at most two. If all positive nodes lie in $[h,3]$, take scales $s=2^j h$, $j=0,\ldots,\lceil\log_2(3/h)\rceil$. The product $D$ of the contractions has norm at most $1/3$ since every node lies within a factor two of some scale. Telescoping and $\|B\|\le1$ give $\|B\|_*\le 4\#\{s\}+\|B\|_*/9$.

For the difference $E=B-B_0$ use common scales. At each scale
$$
 E-D_s E D_s
 =(B-D_s B D_s)-(B_0-D_s^0 B_0 D_s^0)
   +D_s B_0 D_s-D_s^0 B_0 D_s^0.
$$
Here $\|D_s-D_s^0\|\le C\eta/(ds)$ by the derivative of the scalar function on the positive axis. The first difference on the right has rank at most four and operator norm at most $2\|E\|+2\|D_s-D_s^0\|=O(\eta)$ for $h\ge1/d$. The last difference has trace norm at most $2\|D_s-D_s^0\|\,\|B_0\|_*$. Sum by telescoping with the current contractions, use $\sum_s(ds)^{-1}\le2$, and absorb $\|E\|_*/9$. This proves (6) for $h=1/d$. Empty blocks give zero.

To take $h=c/n$ uniformly in $\delta$, a low-energy estimate is useful. Any solution of the reference recurrence
$b_l v_{l+1}=\lambda v_l-b_{l-1}v_{l-1}$, $|\lambda|\le1$, has comparable adjacent pair norms throughout the path. Indeed on pairs $(v_l,b_{l-1}v_{l-1})$ the step with $b=b_l$ is
$$
 (u,v)\longmapsto ((\lambda u-v)/b,bu).
$$
It preserves $b^2u^2-\lambda uv+v^2$, uniformly positive definite for these $b,\lambda$. Changing $b$ between steps costs a factor at most $\exp(C|\Delta b^2|)$, with bounded total exponent. This controls all subproducts and inverses, including the left boundary pair $(v_1,0)$. Hence normalized eigenvectors at $|\lambda|\le1$ satisfy $|v_l|\le C/\sqrt n$ by summing pair norms. Also two eigenvalues in $[-1,1]$ are separated by $c/n$. Start their recurrences with $(1,0)$ and telescope products at the two energies. Each component differs by at most $Cn|\lambda-\lambda'|$, while each vector has length at least $c\sqrt n$ and distinct eigenvectors are orthogonal. Applying this to zero and the positive low nodes, and reducing the constant after displacements of at most $4\eta/d$, permits $h=\max(1/d,c'/n)$ with $c'>0$ absolute. We use $M=1+\log n$ henceforth. Moreover $x_i\ge ci/n$ for all original positive indices.

The anti-diagonal sum in (3) uses twice the diagonal of $B$ and possibly a single zero-node term. The absolute diagonal sum of a matrix is bounded by its trace norm. The zero-node term is bounded by operator norm. Integrating (3) and using (4), (6) and §5 now gives, uniformly in $k$ and for **either** stage,
$$
 \Delta\sum_{p<k}(-1)^p h_p
  =\sum_{i\in F}L_i(\Pi_k^0)_{i,-i}+O(\eta^2 M). \tag{7}
$$

## 7. One rounding controls every cut

We bound the expected maximum over $k$ of the absolute linear term in (7) by $C\eta$. Zero costs $O(\eta)$. On positive original nodes $x_i>1$, the sum of absolute anti-diagonal entries is at most 2: the positive-negative commutator block has rank at most two and norm at most 2 (use the two off-diagonal blocks relative to a projection for the full commutator), and its diagonal is $2x_i(\Pi_k^0)_{i,-i}$.

For $0<x_i\le1$, set $a_i(k)=(\Pi_k^0)_{i,-i}$. We have
$$
 |a_i(k)|\le C/i,\qquad |a_i(k+1)-a_i(k)|\le C/n. \tag{8}
$$
Indeed the projection entries are twice the sums of products of the corresponding first $k$ rows of $U$. An added row gives the second bound by §6. Multiplying the sum by $2x_i$ telescopes the three-term recurrence, leaving twice $b_k$ times a difference of products of rows $k-1,k$ (degrees starting at zero). Each product is $O(1/n)$ by §6. This proves the first bound, with $k=0$ immediate.

On a block $B$ with $m\le i<2m$, $m$ dyadic, retain only fixed positive low nodes. By (5) the operator norm of the coefficient matrix on this block is at most $C\eta\sqrt{\log(2+m)}$ (row/column sum bound). Thus for each $k$ the coefficient vector of $\sum_{i\in B}a_i(k)L_i$ in the independent centered variables $e_a$ has Euclidean norm at most
$C\eta\sqrt{\log(2+m)/m}$. For clarity, a centered variable in $[-1,1]$ has exponential moment at most $\cosh t\le\exp(t^2/2)$ by convexity. Independence and the exponential bound for the maximum of both signs therefore give an expected absolute maximum over $K$ choices bounded by the last norm bound times $\sqrt{2\log(2K)}$ (apply Jensen to the log of the sum of exponentials and optimize).

Use at most $C m^2$ equally spaced integer cuts with mesh at most $2n/m^2$ when $m^2\le n$, and all cuts otherwise. By (8) and $\|L\|_\infty\le C\eta$ the off-mesh error is at most $C\eta/m$. The expected maximum on this block is at most
$$
 C\eta\left(\frac{\log(2+m)}{\sqrt m}+\frac1m\right).
$$
The sum over powers of two converges. Negative indices duplicate the same sum. Summing the expected maxima for the two stages proves existence of one joint rounding with both maxima bounded by $C\eta$. The second linear term uses original nodes and projections because (7) already bounded all cross-stage errors.

## 8. Middle parameter and conclusion

The two reflection restrictions of $J$ have the same first $n-1$ sites, and the symmetric one adds the middle site with edge $\sqrt2\, b_{n-1}$. Their traces of squares differ by $4b_{n-1}^2$, whence
$$
 2b_{n-1}^2=\sum_{i=1}^{n-1}\sigma_i x_i^2 .
$$
In each moving class $\sigma_i$ is constant. Partial summation against the monotone bounded $x_i$ gives a change $O(1/R+n/R^2)=O(\eta)$ in this identity. The reference edge is bounded below, so the log edge square changes by $O(\eta)$. The middle log parameter differs from its neighbor by plus or minus this log edge square.

By (2), (4), (7) and §7, the maximum absolute log change over all parameters is at most $C(\eta+\eta^2(1+\log n))$. Take
$$
 R=K d\left(\delta^{-1}+\sqrt{(1+\log n)/\delta}\right)
$$
with a sufficiently large absolute $K$. Including the reference logs, every absolute log is at most $\delta/2$, which places both parameter lists in $[1-\delta,1+\delta]$. Section 2 proves exact transfer at $\pi R$ and hence (1).

The existence argument does not give a sharp numerical $K$. Getting linear time this way would require additional control of the nonlinear term of (7), or a different choice of spectra. A loss in that bound supplies no superlinear lower bound on optimal transfer time.
