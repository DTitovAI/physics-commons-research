# Flux winding, reciprocal transport and edge displacement

Denis Titov · Independent researcher

[PC-5230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5230) asks for sufficient physical conditions or a counterexample. Here are three distinct conclusions.

1. This file gives sufficient conditions using transport and charge fluctuations **in the Hermitian parent**. A uniform point gap and nonzero winding force enough bias even if the bias can decrease with size.
2. [Free rings](free.md) proves that for every one-orbital translation-invariant free chain of fixed range and bounded hopping amplitudes at positive particle and hole densities, nonzero winding requires a spectral distance $O(1/L)$.
3. [Ordered defects](defects.md) constructs an interacting chain with a uniform gap and winding of magnitude one at odd lengths and two at even lengths but no macroscopic displacement for almost all vectors of an explicit type of eigenbasis. Its open spectrum is degenerate. It tests the simplicity requirement and does not refute the simple-spectrum implication.

We make no claim of a particular simple interacting chain satisfying all the sufficient hypotheses simultaneously. The unrestricted implication and the separate Lean counterexample target are left open.

## 1. Conditions on the reciprocal system

Work at fixed particle number $N$, with $N/L\to\rho\in(0,1)$, in dimension $M=\binom LN$. Use the centered dipole

$$
 D=\sum_{j=1}^L x_j n_j,\qquad x_j=(j-(L+1)/2)/L .
$$

Thus the observable of the question is $X=\langle D\rangle/N$. We have $\|D\|=N(L-N)/(2L)\le L/8$ by packing one end.

Start with a number-conserving Hermitian parent with translation-invariant interactions of bounded strength and fixed finite range. The usual real twist keeps this parent Hermitian. On an unwrapped support let $d$ be the sum of particle displacements in a local transition, in lattice units. Multiply its matrix element by $e^{g_L d}$ for real $g_L$. Reverse transitions have the opposite $d$. On a ring use the local unwrapped coordinates even for terms across the cut, with the usual phase for the charge crossing the cut. For fixed range and large $L$ this is unambiguous. The sum of the norms of individual local matrix terms is at most $J L$ and $|d|\le r_0$ for constants independent of size. Put $C=\max(1,J r_0 e^{r_0})$. Deleting terms crossing the cut gives precisely

$$
 H_{\rm op}=e^{g_L LD} K e^{-g_L LD},
$$

where $K$ is the open Hermitian parent. We assume a simple open spectrum. Denote its orthonormal **parent** eigenbasis by $u_i$.

Here are the two extra tests. All constants are uniform in sufficiently large $L$.

* **Transport.** There exists a time $t_L$ with $M^{-1}\mathrm{Tr}(D(t_L)-D)^2\ge4\eta L$, where $D(t)=e^{itK}De^{-itK}$ and $\eta>0$. This is an infinite-temperature correlation in the fixed-number space.
* **Regular charge statistics.** For a fixed $r>0$, the functions $F_i(z)=\langle u_i,e^{zD}u_i\rangle$ have no zeros in $|z|<r$ except possibly for $o(M)$ indices. It suffices instead that in a fixed real interval about zero their logarithms have third derivative bounded by $B L$ with $B$ fixed, with the same exception convention.

Neither test requires diagonalizing the biased open chain. The second test controls higher cumulants. It is stronger than a variance bound. It can in principle be tested by the roots of ordinary occupation polynomials since the dipole takes values on a grid. An example of a class passing this test alone is Slater determinants. With occupied one-particle isometry $U$ the generating function is $\det(U^\dagger\operatorname{diag}(e^{zx_j})U)$ by expansion in minors. For $|\operatorname{Im}z|<\pi$ the compressed matrix has strictly positive Hermitian part. The free-ring theorem explains why that observation by itself cannot furnish a full example.

**Proposition.** Suppose the two tests hold and the ring spectra remain at distance at least $\delta>0$ from $E_L$ for all twists, with nonzero determinant winding for all sufficiently large $L$. Put

$$
 b=\min(1,\delta/C),\qquad
 \theta=\min(2b,r/2,\eta r^2/16).
$$

Under the disk version, for all sufficiently large $L$ at least $\eta^2/16$ of the normalized open right eigenvectors obey

$$
 \operatorname{sgn}(g_L)\,X \ \ge\ \eta\theta/4 .
$$

Under the real third-derivative version take $\theta$ at most $2b$, within the interval, and with $B\theta\le\eta/4$. We do not require a fixed sign of the bias across sizes.

## 2. The ring determines a scale

If a ray from $E_L$ misses the spectra of the entire flux loop, choose the logarithm on the corresponding slit plane after subtracting $E_L$. The sum of this logarithm over the eigenvalues with algebraic multiplicity is a continuous periodic logarithm of the determinant, even at degeneracies. Thus nonzero winding forces a spectral point on each of the two vertical rays, possibly at different twists. Their imaginary parts differ by at least $2\delta$.

For $|g_L|\le1$ the ring differs from its Hermitian parent by norm at most $C L |g_L|$ by the scalar mean value bound for every term. Taking a normalized right eigenvector bounds the absolute imaginary part of any eigenvalue by this same norm. Hence $L |g_L|\ge b$, also true for $|g_L|>1$. This uses a spectral gap in the complex plane and requires no bound on eigenvector condition numbers.

## 3. Transport supplies many extensive variances

Write $\mu_i=\langle D\rangle_i$ and $v_i=\langle D^2\rangle_i-\mu_i^2$ in the parent states. In their basis the diagonal of $D(t)-D$ vanishes and the off-diagonal multipliers have modulus at most two. Therefore

$$
 4\eta L\le M^{-1}\mathrm{Tr}(D(t_L)-D)^2
 \le 4 M^{-1}\sum_i v_i .
$$

Here are elementary bounds preventing concentration on a negligible set. Write $S_k=\sum_j x_j^k$ and $p_j=(N)_j/(L)_j$ using falling factorials, for $L\ge4$. At infinite temperature each set of $j$ distinct sites is occupied with probability $p_j$. Since $S_1=0$,

$$
 M^{-1}\mathrm{Tr}D^2=(p_1-p_2)S_2=\frac{N(L-N)(L+1)}{12L^2}\le L/24 .
$$

Expanding the fourth moment by coincidence types $4,31,22,211,1111$ gives respectively the contributions $p_1 S_4$, $-4p_2 S_4$, $3p_2(S_2^2-S_4)$, $6p_3(2S_4-S_2^2)$, $p_4(3S_2^2-6S_4)$. Their sum is

$$
 (p_1-7p_2+12p_3-6p_4)S_4+3(p_2-2p_3+p_4)S_2^2\le 2L^2
$$

by $S_4\le L/16$ and $S_2\le L/12$. Consequently $M^{-1}\sum_i v_i^2\le 2L^2$ and $M^{-1}\sum_i\mu_i^2\le L/24$ by scalar Jensen inequalities. The fraction $q$ of indices with $v_i\ge\eta L/2$ satisfies $\eta L/2\le\sqrt{2q}\,L$ by Cauchy–Schwarz on that set. Thus $q\ge\eta^2/8$. For any fixed choice of $\theta>0$ in the proposition, the fraction with $|\mu_i|>\eta\theta L/8$ tends to zero. After discarding these and the exceptions to regularity we retain at least $\eta^2/16$.

## 4. From susceptibility to actual right eigenvectors

Set $s=\operatorname{sgn}(g_L)$ and $f(z)=\log F_i(sz)$ for a retained index, choosing $f(0)=0$. In the zero-free disk $\operatorname{Re} f\le rL/8$. For its Taylor coefficients $a_k$, $k\ge1$, one has $|a_k|\le L r^{1-k}/4$. Indeed, on a circle of radius $R<r$ the $k$th positive Fourier coefficient of $\operatorname{Re}f$ is $a_k R^k/2$. Its magnitude is bounded by the mean of the nonnegative function $rL/8-\operatorname{Re}f$, namely $rL/8$. Let $R\uparrow r$. Since $\sum_{k\ge3} k x^{k-1}\le 8x^2$ on $0\le x\le1/2$,

$$
 |f'(\theta)-s\mu_i-v_i\theta|
 \le 2 L\theta^2/r^2\le \eta\theta L/8.
$$

The real third-derivative alternative gives the same last error by Taylor's theorem. Hence $f'(\theta)\ge\eta\theta L/4$. On the whole real axis the real logarithm is convex because its second derivative is a tilted variance. The normalized right eigenvector proportional to $e^{g_L LD}u_i$ has $s\langle D\rangle=f'(2|g_L|L)\ge f'(\theta)$. Division by $N\le L$ finishes the proof.

For a fixed nonzero bias the scale step can be omitted. The argument then proves displacement from the parent conditions alone. The transport test is substantial, as [the constrained example](defects.md) illustrates. The proposition gives a conditional mechanism for the implication, without identifying flux winding with an eigenstate count.
