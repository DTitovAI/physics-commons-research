# A sine-weight proof and elementary subdivision for dyadic state-transfer times

Denis Titov · [PC-90519](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90519)

## 1. Result and scope

Let $A$ be the adjacency matrix of a simple undirected unweighted graph on $n$ vertices and $a\ne b$. Write $U(t)=\exp(itA)$. Pretty good state transfer (PGST) means $\sup_{t>0}|U(t)_{ab}|=1$.

* The decision problem is in deterministic polynomial time. This part is prior work. Section 2 gives the argument of [Henriksson, Theorem 1 and Lemma 2](https://zenodo.org/records/24972510), with the parity test written for gaps.
* On **every** positive instance, given a rational $0<\varepsilon<1$, we construct a positive **dyadic rational** time $t$ with $|U(t)_{ab}|^2>1-\varepsilon$. The bound below holds even in a prescribed late window. It has no Diophantine conjecture or rank restriction. The square of the modulus gives a stronger guarantee than the amplitude requested in the problem.
* Let $s=d+1$ be the size of the common support. Let $D$ be the product of the factorials of the degrees of the distinct irreducible factors over $\mathbb Q$ of the support polynomial. One may instead use $s!$, or any certified positive integer upper bound for the degree of its splitting field. The complexity statements use the default product unless stated otherwise. The construction does not form that field.
* Put $\eta=2^{-h}$ for the **largest** dyadic power with $256\eta^2\le\varepsilon$. Let $R$ be the smallest power of two with $R^2\eta^2\ge4d$. Set
$$
 B=4ndR,\qquad M=2^{\lceil\log_2 B\rceil},\qquad
 N=16M B^{D-1}.
$$
For every integer $q\ge0$, at least one index $q<j<q+2N$ works at $t=j/M$. Thus from zero the waiting time is less than $32 B^{D-1}$. Starting at a given nonnegative real time, take $q$ to be its floor in grid units. The bound holds for the additional wait. With $q=0$ the numerator needs at most $\lceil\log_2(2N)\rceil$ bits and the denominator $1+\log_2 M$ bits. For fixed graph the physical time bound is $O_G(\varepsilon^{-(D-1)/2})$.
* Section 5 states the existing integer-programming complexity bound for the timing step, $n^{O(n)}$ times a polynomial in the binary input length and $\log(q+2)$. Section 6 gives an elementary alternative with worse dependence on precision. A polynomial bound in $n$ for finding a time is not claimed.

The source question is [Coutinho and Guo, Open Problem 2.4](https://arxiv.org/abs/2404.02236). The earlier work already includes a terminating search for a sequence of times. The contribution offered for review is an alternative proof and an elementary construction. The two questions are covered using prior work. No priority is claimed for the decision procedure, the waiting window, its bit length, the precision exponent or the best algorithmic cost. See [priority and scope](review.md).

### 1.1 Earlier quantitative bounds

As pointed out in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/4488#issuecomment-7956136227), [Banaszczyk (1993), Theorem 2.2](https://link.springer.com/article/10.1007/BF01445125) already yields the same dyadic waiting window and bit-length bound on applying the covering estimate with the algebraic norm bound on the projected dual lattice. Exact relations restrict the flow to its orbit subtorus. The parity condition (1) puts the sign target on this subtorus. A time offset merely translates that target along the same flow. Thus the late-window form does not establish priority either.

For a fixed graph, [Bounemoura (2015), Theorem 1](https://arxiv.org/abs/1506.06469) already gives the same precision exponent. The orbit filling time is bounded by the small-divisor function at inverse phase tolerance up to graph-dependent constants. The algebraic norm estimate gives growth at most of order $T^{D-1}$ at argument $T$, and phase accuracy of order $\sqrt{\varepsilon}$ suffices. Thus the exponent $(D-1)/2$ is also available from that theorem. These are applications of earlier general results to this graph setting.

## 2. Decision test and phase target

For each vector $e_a\pm e_b$, find the first dependence of its Krylov columns through order $n$, giving monic relative minimal polynomials $m_\pm$. Orthogonal spectral resolution shows that their roots are simple, exactly the eigenvalues seeing the respective vectors. They are coprime precisely when at every supported eigenvalue the two vertex projections agree up to sign. Indeed a projection vanishes on at least one of the two vectors precisely under this condition. A projection seeing just one vertex would see both vectors. Test coprimality first.

This condition is necessary. Along times with modulus tending to one, by compactness pass to limits of the eigenphases and the overall phase. The norm of the transferred vector minus a phase times the target tends to zero by unitarity. Real spectral projections force the signs. On passing this test, index the roots of $m=m_+m_-$ by $\theta_0,\ldots,\theta_d$. Both polynomials have positive degree. Denote the sign by $\sigma_i=+1$ on $m_+$ and $-1$ on $m_-$. Set
$$
 \alpha_i=\theta_i-\theta_0,\qquad (-1)^{b_i}=\sigma_i\sigma_0,
 \quad b_i\in\{0,1\},\qquad 1\le i\le d .
$$
Removing a unit scalar, the amplitude is
$$
 w_0+\sum_{i=1}^d w_i\exp(i(t\alpha_i-\pi b_i)),\qquad
 w_i=\|E_{\theta_i}e_a\|^2>0,\quad\sum_{i=0}^d w_i=1.
$$
Alignment along a sequence forces
$$
 \forall k\in\mathbb Z^d,\quad k\cdot\alpha=0
 \ \Longrightarrow\ k\cdot b\in 2\mathbb Z. \tag{1}
$$
Conversely, Sections 3–4 prove sufficiency with explicit bounds. This is the usual parity criterion, also used in [Irrational quantum walks](https://arxiv.org/abs/2208.08971).

For completeness, let $G_{ij}$ be the normalized field trace of $\theta_i\theta_j$ from the splitting field. Its value is minus the subleading coefficient of the monic minimal polynomial of the product divided by that polynomial's degree. All embeddings are real. If $C$ has columns $e_i-e_0$, $1\le i\le d$, then $k^t C^tGC k$ is the average over embeddings of the squares of the conjugates of $k\cdot\alpha$. Hence the rational kernel of $C^t G C$ gives exactly the relations. Clear denominators and test **integer** feasibility of
$$
 C^tGC k=0,\qquad b^t k-2z=1.
$$
Use Hermite normal form on the augmented column membership problem. A solution rejects the instance. Testing a denominator-cleared rational basis alone could lose odd relations.

To compute $G$, form the characteristic polynomial of the tensor square of a companion matrix for $m$. Its roots with multiplicity are the pair products, including zero. Factor the square-free part over the rationals and isolate its distinct real roots. Interval multiplication after refining the isolated support roots identifies each product uniquely. Repeated products use the same isolated root. The polynomials $m_\pm$ divide the monic integer characteristic polynomial, all root moduli are at most $n$, and the product polynomial has degree at most $n^2$ and roots of modulus at most $n^2$. The coefficient lengths of the polynomials and their monic factors are polynomial by elementary symmetric sums. Krylov entries have $O(n\log(2n))$ bits. Standard polynomial bit algorithms for rational linear algebra, univariate rational factorization, real-root isolation and refinement, and integer normal forms apply, as in Henriksson §2. In particular distinct roots of the square-free parts are separated by $2^{-\mathrm{poly}(n)}$ or more by the nonzero integer discriminant and the root bound. Refinement can use disjoint enlarged intervals with certified positive gaps. These steps prove the claimed decision bound.

## 3. A nonnegative window that tolerates all exact resonances

Use radians. Put $x_i(t)=t\alpha_i-\pi b_i$, $g_\ell=\sin(\pi\ell/R)$ for $1\le\ell<R$, and $g_\ell=0$ otherwise. Let
$$
 F(x)=\prod_{i=1}^d\sum_{\ell=1}^{R-1}g_\ell e^{i\ell x_i},
 \qquad Q(x)=|F(x)|^2,\qquad
 H(x)=Q(x)\sum_{i=1}^d(1-\cos x_i).
$$
For $P=Q,H$, write $P(x(t))=\sum_\omega P_\omega e^{it\omega}$, **collecting equal real frequencies**. A subscript zero denotes the time mean. Both functions are nonnegative, so $|P_\omega|\le P_0$ by averaging against a unit exponential. This includes the case $P_0=0$.

Write $F=\sum a_k e^{ik\cdot x}$, with nonnegative coefficients extended by zero. For any Laurent polynomial the time mean on this orbit is the sum of its coefficients at relations $k\cdot\alpha=0$, because (1) makes every translation sign there positive. In particular $Q_0\ge\sum_k a_k^2>0$. For each coordinate,
$$
 (a_{k-e_i}+a_{k+e_i})/2\ \ge\ \cos(\pi/R)a_k.
$$
This is the sine recurrence on the support and nonnegativity outside. Convolution with the reflected nonnegative array preserves the inequality, so every Laurent coefficient of $Q\cos x_i$ is at least $\cos(\pi/R)$ times the corresponding one of $Q$. Summing over relations proves
$$
 H_0\le d(1-\cos(\pi/R))Q_0\le \frac{d\pi^2}{2R^2}Q_0. \tag{2}
$$
This estimate compares the grouped means even for highly dependent gaps. The point of the sine weights is that the recurrence compares coefficients **before** summation over the exact relations. No basis of the orbit subtorus is required for this proof of the window.

## 4. From a time mean to a finite grid

Every frequency of $Q,H$ has the form $k\cdot\alpha$, $|k_i|\le R-1$. Every conjugate of a difference of two frequencies has modulus at most $4ndR=B$ since the support polynomial is rational and all its roots have modulus at most $n$. A nonzero difference is an algebraic integer. Its nonzero norm has absolute value at least one, giving separation
$$
 \delta=B^{1-D}.
$$
The field degree is at most the stated product by the faithful action on the root sets of the irreducible factors. This norm argument uses only an upper bound on the degree. Also $|\omega|/M\le1$. In particular there is no grid aliasing.

Average at indices $j=q+N+u-v$ with $u,v$ independent uniform on $\{0,\ldots,N-1\}$. For $\omega\ne0$ the modulus of the multiplier is
$$
 \left|N^{-1}\sum_{u=0}^{N-1}e^{iu\omega/M}\right|^2
 \le \frac{\pi^2 M^2}{N^2\omega^2}.
$$
Here $|\sin y|\ge 2|y|/\pi$ on $[-\pi/2,\pi/2]$. On each side of zero the $r$-th distinct frequency in order of increasing magnitude is at distance at least $r\delta$ from zero. Zero is included for spacing even if its coefficient vanishes. Consequently
$$
 |\mathbb E P(x(j/M))-P_0|
 \le P_0\,\frac{2\pi^2M^2}{N^2\delta^2}\sum_{r\ge1}r^{-2}
 = P_0\,\frac{\pi^4}{768}<P_0/4
$$
when $P_0>0$, with zero error otherwise. The shift $q$ costs nothing. Dividing the upper estimate for $H$ by the lower one for $Q$ and using (2), at least one index with $Q>0$ satisfies
$$
 \sum_i(1-\cos x_i)\le \frac{5d\pi^2}{6R^2}
 \le \frac{5\pi^2}{24}\eta^2 < 8\eta^2.
$$
Since $1-\cos(2\pi v)\ge8\|v\|_{\mathbb R/\mathbb Z}^2$, every coordinate of this index satisfies
$$
 \left\|j\alpha_i/(2\pi M)-b_i/2\right\|_{\mathbb R/\mathbb Z}<\eta. \tag{3}
$$

The distinct feature of §§3–4 is the direct finite-grid argument. It bounds the relative errors for both nonnegative means by grouping frequencies and summing an inverse-square tail. The rest of the construction can therefore use a positive average on a specific finite rectangle. This does not improve the quantitative bounds credited in §1.1.

## 5. Returning a rational time without a transcendental equality test

Compute dyadic approximations $c_i$ to $\alpha_i/(2\pi M)$ with error at most $\eta/[4(q+2N)]$. Use certified univariate root refinement and rational interval arithmetic for $\pi$, for example Machin's identity and alternating arctangent series. Solve
$$
 q+1\le j\le q+2N-1,\qquad
 -3\eta/2\le jc_i-b_i/2-z_i\le 3\eta/2\qquad(1\le i\le d) \tag{4}
$$
in integers $j,z_1,\ldots,z_d$. Equation (3) ensures feasibility. Every answer has true phase errors in turns at most $7\eta/4<2\eta$. By the real part of the aligned amplitude the success probability is at least
$$
 (1-8\pi^2\eta^2)^2\ \ge\ 1-16\pi^2\eta^2>1-\varepsilon.
$$
Output $j/M$. The strict slack is deliberate.

Put $L$ equal to the input bit length including the tolerance, plus $\log_2(q+2)$, plus $\lceil\log_2(2N)\rceil+\log_2 M+h$. Constructing the powers, approximations and cleared rational inequalities costs $\mathrm{poly}(n,L)$ bit operations. In particular $\log(2N)=O(D\log(2n/\varepsilon))$. Directly trying all $2N-1$ indices using nearest integers costs $N\,\mathrm{poly}(n,L)$. Alternatively apply [Lenstra's fixed-variable theorem](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) to (4) with $d+1$ variables. A decision implementation suffices by binary search on the upper endpoint for $j$. For bounded $s$, $D$ is bounded, so this is polynomial in the input length, including **binary** precision. For a strictly increasing divergent sequence choose $\varepsilon=2^{-k}$ and $q=\lceil M(t_{\rm previous}+1)\rceil$, starting with previous time zero.

### 5.1 Existing complexity bound for variable dimension

For (4), fixed-dimension integer programming is not the strongest available comparison. As reviewed by [Dadush, Eisenbrand and Rothvoss (2024), §1](https://ir.cwi.nl/pub/34136/34136.pdf), Kannan's integer-programming algorithm already gives the dimension factor $s^{O(s)}$ times a polynomial in the binary encoding length. Here $s=d+1\le n$. The stipulated $D$ is at most $n!$, so the polynomial cost in $L$ above absorbs at most another $n^{O(n)}$ factor beyond a polynomial in the original binary input length and $\log(q+2)$. The same applies to the number of feasibility tests in the indicated binary search. Thus (4) already gives an $n^{O(n)}$ bound times that polynomial, including producing a time. This observation uses existing algorithms.

## 6. Elementary subdivision of the averaging rectangle

The reason to include this construction is to obtain a witness directly from the sine-weight proof without invoking an integer-programming solver. It uses finite sums and rational precision control. For $q=0$ it costs $(n/\varepsilon)^{O(n)}$ bit operations, also when $s$ grows. For arbitrary $q$ include a factor polynomial in $\log(q+2)$. This cost depends on the value of $1/\varepsilon$ and is generally worse in precision than §5.1, which is polynomial in the binary precision for fixed $n$. It supplies no complexity improvement. No decision about equality of nearly cancelling frequencies is needed.

Let $S=Q-H/(8\eta^2)$. Since $Q_0\ge(R/2)^d\ge1$ by the sine-square sum, (2) and Section 4 show the triangular average of $S$ is at least
$$
 \left(\frac34-\frac{5\pi^2}{192}\right) Q_0>\frac{2}{5}.
$$
Treat this as an average over the integer rectangle in $(u,v)$. Repeatedly bisect a nonsingleton side into two contiguous parts of nearly equal sizes. Compute both child averages to absolute error at most $1/(32K)$, where $K=2\lceil\log_2 N\rceil+2$. Keep the larger computed average. Each step loses at most $1/(16K)$ from the true parent mean, since one child has at least that mean. Within $K$ steps a singleton with $S>0$ remains. This implies (3) and yields the same transfer guarantee.

Here are details of the precision cost. Expand $S$ as the sum over pairs of multi-indices of $F$ and its conjugate, multiplying by the constant and the $2d$ single-coordinate exponentials in the loss. There are at most $T=(2d+1)R^{2d}$ terms, each bounded by $C=2+d/\eta^2$ in absolute value. For each term, the rectangle mean after dividing out its scalar coefficient is the product of a phase at the starting corner and two normalized geometric sums, one conjugated. For a side of length $m$ compute a sum by doubling blocks: a concatenation of lengths $r,s$ has phase power $p_r p_s$ and mean $(r A_r+s p_r A_s)/(r+s)$, where $p_r=e^{ir\omega/M}$ and $A_r$ is the mean on indices $0,\ldots,r-1$. Binary recursion uses $O(\log(m+1))$ operations. It works unchanged at exact zero. Phase powers for the starting corner use binary powering as well.

For an explicit precision prescription first divide all scalar factors of size up to $C$ by $C$. Apart from the final summation all exact intermediate phases, means, normalized scalars and products have modulus at most one. With absolute local error $\le 2^{-P}$ in the unit inputs and each rounded complex operation, errors at depth $l$ are at most $8^{l+1}2^{-P}$ while this bound is below one. This follows by the product rule for errors and convexity for the weighted sum, which may be rounded once using the exact rational weights. Taking $l_*=100(d+1+\lceil\log_2(q+2N+2)\rceil)$ dominates the depth of the indicated binary doublings, concatenations, corner powering and coefficient products. Take $P=4(l_*+1)+\lceil\log_2(128KTC)\rceil$. Unit inputs can be enclosed to this precision with polynomially many bit operations in $n,L,P$ by refining the roots to an additional $O(\log(ndR))$ guard bits, using bounded-argument sine and cosine series, and rounding. Summing the dyadics exactly then rescaling by $C$ gives the promised accuracy. All the work therefore costs $T\,\mathrm{poly}(n,L,\log T)$ including the bisections. The bound follows from $D\le n!$ with the default choice and $R=O(\sqrt{d/\varepsilon})$, with an additional polynomial in the rational input length if the fraction encoding is redundant.
