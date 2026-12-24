# 2. A logarithmic cost for a rectangle in three dimensions

Use the Wilson convention of [part 1](1-seam.md), $b\ge1$. There are two periodic axes $x,t$ with periods $D_x,D_t\ge3$ and a third axis $y$, free or periodic. In $y$ allow any interval of $m\ge1$ edges in the box, including boundary edges, or a non-wrapping subarc of length less than the period. Let $D_{m,x}(n)$ be the expectation of $\|I-U_{m\times n}\|_F^2$ for this interval and $n$ edges in $x$, with the Frobenius norm. The interval's position is suppressed. Put $D_{m,x}(0)=0$.

**Rectangle estimate.** If $\min(D_x,D_t)\ge m/2$ and $1\le n<D_x$, then
$$
 D_{m,x}(n)\ \le\ C_N\,\frac{\max(m,n)\log(2+\min(m,n))}{b}. \tag{1}
$$
The same holds on exchanging $x,t$. Constants below are independent of the box, the position, both lengths and $b$. The logarithm is natural.

## Transfer and a comparison for an average of lags

Here are the ingredients of [6601, part 3](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/3-paths.md) with the length range and averaging argument we need. Take a periodic axis of period $D$ as time. For a slice observable $G$ made of averages of path transports with fixed endpoints, choose temporal gauge on the compared arc. Write $C_\ell(G)$ for the expected real Frobenius inner product at lag $\ell$ and $D_G(\ell)$ for the expected squared difference. For an open path this compares its copies using the temporal transports at the endpoints. Gauge invariance of the squared norm and periodic translation give $D_G(\ell)=2(C_0(G)-C_\ell(G))$.

Let $R$ be the raw transfer and $\Pi$ the gauge projection. With the residual gauge integration on the complementary arc, expanding
$\sum_{\alpha,\beta}\operatorname{Tr}(\Pi R^{D-\ell}G_{\alpha\beta}^*R^\ell G_{\alpha\beta})/\operatorname{Tr}(\Pi R^D)$
gives
$$
 C_\ell(G)=\sum_{i,j,\alpha,\beta}
 \frac{\lambda_i^D}{\operatorname{Tr}(\Pi R^D)}
 r_{ij}^{\ell}|\langle j,G_{\alpha\beta}i\rangle|^2,\qquad
 r_{ij}=\lambda_j/\lambda_i,\quad 0\le\ell<D.
$$
Here $i$ ranges over physical modes with positive eigenvalue, $j$ over **all** raw modes, $0^0=1$. The entries are multiplication operators. The eigenvalues are nonnegative. In particular $D_G$ is nonnegative and concave on these integers and $D_G(0)=0$. Hence $D_G(n)/n$ is nonincreasing for positive $n<D$. A straight $y$ transport yields exactly $D_{m,x}$ when the lag is in $x$.

For integer $h\ge1$, $h+1<D$, set $\overline D_G(h)=h^{-1}\sum_{\ell=0}^{h-1}D_G(\ell)$. For any approximant $A$ of the same covariance type,
$$
 \overline D_G(h)\le 2\,\mathbb E\|G-A\|_F^2+hD_A(1). \tag{2}
$$
Indeed, writing $S=\sum_{i=0}^{h-1}r^i$ and $Q=S/h$, for **every** $r\ge0$,
$$
 Q^{-1}=h(1-r)+hr^h/S
 \le h(1-r)+r^{(h+1)/2}
 \le h(1-r)+(1+r^{h+1})/2 .
$$
The first bound uses the geometric mean of the terms of $S$, with zero handled directly. Apply
$Q|g|^2\ge 2\operatorname{Re}(\bar g a)-Q^{-1}|a|^2$
entry by entry in the expansion, where $g,a$ are the matrix elements of $G,A$. The inverse-weight term summed with the spectral weights is bounded by
$h(C_0(A)-C_1(A))+(C_0(A)+C_{h+1}(A))/2\le hD_A(1)/2+C_0(A)$.
Completeness for the cross term at lag zero now gives (2). This avoids assuming $r_{ij}\le1$.

## One step

For a probability average $A$ of products of length at most $3b$ with each unoriented edge used at most once per product, let $p_e$ be the probability of using edge $e$. Then
$$
 D_A(1)\le C_N b^{-1}\sum_e p_e^2 . \tag{3}
$$
This also holds after taking the trace of each product, with another constant, by $|\operatorname{Tr}H|^2\le N\|H\|_F^2$ on differences in temporal gauge. In the trace application below the products are closed and may have different base points.

For clarity, the adjacent-slice density with $\exp(b X\cdot Y)$ removed has kernel proportional to $a(X)(R^{D-1}\Pi)(Y,X)a(Y)$, positive semidefinite by commutation. The dot product uses real and imaginary entries. Extend products to arbitrary matrices by taking the adjoint on reversal. Apply the kernel to the identical real Hilbert space features
$$
 e^{\sqrt b X\cdot z-b|X|^2/2}\,[A(z/\sqrt b-X)-A(X)]
$$
at $X,Y$, integrated against a standard real Gaussian $z$ on all entry coordinates. The two exponentials restore the removed density and shift the Gaussian mean to $\sqrt b(X+Y)$. The two bracketed terms have opposite means $A(Y)-A(X)$ and $A(X)-A(Y)$ by edge multilinearity. The nonnegative integral and Cauchy-Schwarz bound $D_A(1)$ by the mean squared perturbation at one slice under independent standard entry noises divided by $\sqrt b$. The kernels here are continuous on compact sets and the features have finite integrated square.

For two paths, integrate noises occurring in only one of them first. If they share $k$ unoriented edges, only those edges retain noise, regardless of orientations. The absolute covariance is at most $N[(1+2N/b)^k-1]$ by Cauchy-Schwarz. This is the individual variance with those $k$ edges perturbed, by successively integrating a noisy unitary times its adjoint in either order. Since $k\le3b$, this is at most $C_N k/b$. The mean number shared by two independent draws of a path is $\sum p_e^2$, proving (3).

## A coefficient of exactly one

We prove (1) simultaneously in the two lag directions by strong induction on $m$ with constant $B\ge1$ to be fixed. If $m>b$, use $D\le4N$. Otherwise consider $n\le m$, since for $m<n<D_x$ concavity reduces the estimate to $n=m$. The straight path and (3) give $D_{m,x}(n)\le C_N mn/b$. This handles any fixed bounded range of $n$, including the base case.

Let $U$ be the straight $y$ transport. For $1\le h\le m$, $h+1<D_x$ and $h\ge J$ with $J\ge 8$ a large fixed integer, take the largest power of two $r\le h/J$. Thus $r+1<D_t$. Within the transverse slice, take the $r$ staples that first move $i-a$ steps in $t$, follow $m$ edges in $y$, then return in $t$, $0\le i<r$. Here the anchor $a$ is an integer in $[0,r-1]$. Write $A_a$ for the uniform average of these matrices. Draw $a$ by taking zero half the time and an independent uniform index the other half.

Pairwise squared distances of staples have expectations $D_{m,t}(|i-j|)$. Common end pieces cancel by unitarity, and the offsets occupy an arc shorter than the period. The straight path corresponds to $i=a$. By the Hilbert variance identity,
$$
 2\,\mathbb E_a\mathbb E\|U-A_a\|_F^2
 =2\,\mathbb E_{a,i}D_{m,t}(|i-a|)
   -\mathbb E_{i,j}D_{m,t}(|i-j|)
 =\overline D_{m,t}(r). \tag{4}
$$
Here $i,j$ are independent uniform labels. The random part of the anchor cancels the pair term exactly. The factor two in (2) is fully accounted for.

## Replacing the endpoint legs

Replace each staple by a path that spreads over the lanes gradually at both ends. For offset $d=i-a$ let $j=|d|$ and $\sigma=\operatorname{sign}(d)$. Use relative coordinates. At the near end, for $k=1,2,4,\ldots,r/2$, start at
$(y,t)=(k-1,\sigma(j\bmod k))$.
Advance $k$ unit steps in $y$. If the $k$ bit of $j$ is set, insert a signed $k$-step jump in $t$ just before the $y$ step numbered $j\bmod k$ (numbering from zero). This ends at $(2k-1,\sigma(j\bmod 2k))$. The fan ends at $(r-1,d)$. Use a straight middle segment of length $m-2(r-1)$ and traverse the corresponding far fan backwards, reflected in the $y$ midpoint. For $r=1$ use the straight route.

All paths are edge simple, of length $m+2j\le3b$, and stay within the chosen interval and the same transverse arc. Denote the average by $B_a$. In one stage the $y$ edge's lane modulo $k$, up to sign, or the transverse edge's $y$ position determines the residue of $j$ for each given sign. For each sign at most $r/k$ labels have that residue, counting offset zero with the nonnegative sign. Thus a stage edge has use probability at most $2/k$. Total edge use in that stage is at most $2k$. Different stages have disjoint edge sets, including at their interfaces. The middle uses distinct lanes. Consequently
$$
 \sum_e p_e^2\le C\,[\log(2r)+m/r]. \tag{5}
$$

To compare to a staple, move each transverse jump to the beginning of its fan, processing the stages in increasing order. All earlier jumps have already been collected. The swap crosses a straight $y$ segment of length $m'=k-1+(j\bmod k)\le2k-2$. For $m'=0$ it costs nothing. Otherwise its squared matrix error, after removing unitary factors on both sides, is a rectangle of $y$ length $m'<m$ and transverse lag $k$. It has expectation at most $C B k\log(2+k)/b$ by the induction hypothesis, also for $k>m'$. The far end is treated from its endpoint. Summing square roots over dyadic stages costs a geometric sum. By the triangle inequality in $L^2$ and averaging paths,
$$
 \big(\mathbb E_a\mathbb E\|A_a-B_a\|_F^2\big)^{1/2}
 \le C\sqrt{B r\log(2r)/b}. \tag{6}
$$

## Closing the induction

Write $Y_x(h)=\sqrt{b\overline D_{m,x}(h)}$ and likewise for $t$. Apply (2) with $B_a$ for each anchor, average, and use (3)–(6) and the Euclidean triangle inequality. This gives
$$
 Y_x(h)\le C\sqrt{B r\log(2r)}
 +\sqrt{Y_t(r)^2+C_N h\,[m/r+\log(2r)]}. \tag{7}
$$
The same holds with the axes interchanged. The constant outside the square root is independent of $J,B$.

For $4\le n\le m$, $n<D_x$, start at $h_0=\lfloor n/2\rfloor$. Concavity gives $D_{m,x}(n)\le 2n\overline D_{m,x}(h_0)/(h_0-1)\le10\overline D_{m,x}(h_0)$. Iterate (7), alternating the periodic axes and putting $h_{i+1}=r_i$, until $h_i<J$. Every new lag satisfies the required period condition. The terminal squared $Y$ is at most $C_N Jm$ by the straight-path bound.

The maps $z\mapsto\sqrt{z^2+d}$ for $z,d\ge0$ are 1-Lipschitz. Hence the endpoint errors in (7) can all be moved outside the nested roots and added, while the other terms add as squares. Since $h_i/(2J)<r_i\le h_i/J$,
$$
 \sum_i\sqrt{B r_i\log(2r_i)}\le C\sqrt{(B/J)m\log(2+n)},\qquad
 \sum_i h_i[m/r_i+\log(2r_i)]\le C_J m\log(2+n).
$$
The second estimate uses at most $O(\log(2+n))$ stages and $\sum h_i\le 2m$. Thus
$$
 \sqrt{bD_{m,x}(n)}
 \le (C_N\sqrt{B/J}+C_{N,J})\sqrt{m\log(2+n)} .
$$
Choose $J$ first so the coefficient of $\sqrt B$ is at most $1/2$, then $B$ so $C_{N,J}\le\sqrt B/2$, also covering the trivial and short-lag cases. This completes the induction. No decay assumption for the third direction enters the proof.
