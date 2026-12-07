# A strict high-density AMP comparison on transposed Gallager XOR

**Denis Titov (DTitovAI) · PC-5975 · Gallager part**

## 1. Claim

Fix any even $k\ge4$. There are $m$ constraints, $k$ independent uniform partitions of the constraints into groups of $d$, and one spin per group, so $n=km/d$ and $\lambda=d/k$. Each constraint $a$ has one spin from each partition and an independent uniform sign $J_a=(-1)^{v_a}$. Set

$$
R(\sigma)=\frac1m\sum_a J_a\prod_{i\in a}\sigma_i,\qquad s=(1+R)/2 .
$$

Take $m\to\infty$ through multiples of $d$ first, then $d\to\infty$. For every fixed $k$ as above, one can fix a finite number of AMP steps, independent of $m,d$, for which

$$
\liminf_{d\to\infty}\liminf_{m\to\infty}\sqrt d\,\mathbb E R_{\rm AMP}>2.1,
\qquad
\sqrt d\,\mathbb E R_{\rm DQI}\le2 .
$$

The second bound is finite-size for the phase model of [`III, Eqs. (III.1)–(III.2) and Fig. 3](https://arxiv.org/abs/2509.14509) with $\ell/m\le1/(k\lambda)=1/d$. In particular the expected satisfied fractions have a gap of at least $0.05/\sqrt d$ for each sufficiently large degree and then sufficiently large size. Both statements refer to the **same** ensemble. The classical result includes the node AMP with its explicit memory correction in `5.

The DQI assertion allows arbitrary processing depending on $B$ after the phase, including a decoder with leftover garbage. It assumes the labels enter only through the phase on errors of weight at most $\ell$, with no conditioning on a rare outcome. It does not address unrestricted access to the labels by extra optimization stages, or the separate Poisson inverse-Lipschitz problem without this cutoff. We give no fixed low-degree threshold.

## 2. A general upper bound with random signs

Fix $B$. Purify any randomness, include failure registers, and keep a register for the assignment output. The final vector is

$$
\psi(J)=\sum_{S\subseteq[m],\ |S|\le\ell} J_S u_S,\qquad J_S=\prod_{a\in S}J_a.
$$

Indeed the single phase multiplies the amplitude of each error by this character, and subsequent operations are independent of $J$. Parseval gives $\sum_S\|u_S\|^2=1$. Write $D_a$ for the diagonal contraction giving the product of the output spins in clause $a$. The expected correlation is

$$
\frac2m\operatorname{Re}\sum_S\sum_{a\in S}\langle u_{S\setminus\{a\}},D_a u_S\rangle
\ \le\ \frac2m\sqrt{(m-\mu)\mu},\qquad
\mu=\sum_S |S|\|u_S\|^2.
$$

This is orthogonality in the random labels followed by Cauchy–Schwarz, extending $u_S$ by zero above the cutoff. Thus $\mathbb E R\le2\sqrt{\ell/m}$. The scale of the mean bound for DQI is familiar, see [the original DQI work, especially Theorem 10.1](https://arxiv.org/abs/2408.08292). The proof here needs no code-distance or successful-decoding hypothesis.

The same argument gives an upper tail if desired. Multiplication by $W(J)=m^{-1}\sum_a J_a D_a$ raises Fourier degree by at most one. On degree at most $b$, the lowering part has norm at most $\sqrt{b/m}$ and the raising part at most $\sqrt{(b+1)/m}$. For the latter, each output subset has at most $b+1$ predecessors and each input contributes at most $m$ times. For the former, interchange the two counts with at most $b$ downward choices. Hence for integer $r\ge1$

$$
\Pr(|R|\ge u)\le u^{-2r}\mathbb E\|W^r\psi\|^2
\le [4(\ell+r)/(mu^2)]^r .
$$

At fixed $d$ and $u>2/\sqrt d$ this is exponentially small by choosing $r$ a sufficiently small constant times $m$. The upper bound thus also allows selecting the best of polynomially many ordinary runs, each with a prespecified phase model.

## 3. A Gaussian sign process on a fixed grid

First use directed messages to compute the limiting score. Choose $T\ge1$ and
$0<q_0<\cdots<q_T<1$. Set $q_{-1}=0$,

$$
v_t=\sin(\pi q_t/2),\qquad
f_t(y)=2\Phi(y/\sqrt{1-v_t})-1,\qquad
c_t=\sqrt{\frac{v_{t+1}-v_t}{q_t^{k-1}-q_{t-1}^{k-1}}}\quad(0\le t<T),
$$

where $\Phi$ is the standard normal cdf. All constants are finite on this fixed grid. The functions and their first two derivatives are bounded. For a Brownian motion $B$,

$$
f_t(B_{v_t})=\mathbb E[\operatorname{sgn}B_1\mid B_{v_t}],
\quad
\mathbb E f_s(B_{v_s})f_t(B_{v_t})=q_{\min(s,t)},
\quad
\mathbb E f_t'(B_{v_t})=\sqrt{2/\pi}.
$$

For the middle identity, condition first at the earlier time. Its second moment is the sign correlation of two standard normals sharing their Brownian path up to that time and independent thereafter. The correlation of the normals is $v_{\min(s,t)}$, so the Gaussian angle formula gives $2\arcsin(v_{\min(s,t)})/\pi$. The derivative identity is Gaussian convolution at zero.

Draw independent $S_i\sim N(0,v_0)$ at the variables. Initialize $X_{i\to a}^0=S_i$ and $H_{i\to a}^{-1}=0$. Use

$$
m_{i\to a}^t=f_t(X_{i\to a}^t),\quad
H_{i\to a}^t=\frac1{\sqrt d}\sum_{b\ni i,\ b\ne a}J_b
\prod_{j\in b\setminus i}m_{j\to b}^t,\quad
X_{i\to a}^{t+1}=X_{i\to a}^t+c_t(H_{i\to a}^t-H_{i\to a}^{t-1}).
$$

The full variables $H_i^t,X_i^t,m_i^t$ include all adjacent clauses in the sum, still using directed incoming messages. Independently round $m_i^T$ to a spin with that conditional mean.

For fixed $d,k,T$ the neighborhood of a uniform clause or variable to any required fixed radius is a tree with probability tending to one. In each partition the unexposed group mates are uniform among the remaining clauses, so the collision probability is $O_{d,k,T}(1/m)$ by finite exposure. On a tree the $d-1$ branches in a directed sum are independent, identically distributed up to color relabelling, independent of the root seed, and their summands are centered by the independent signs. For a finite list of times the covariance of a single unscaled summand at $s,t$ is

$$
(\mathbb E m_{j\to b}^s m_{j\to b}^t)^{k-1}.
$$

Inductively the $X$ vector through time $t$ converges in the high-degree limit to $(B_{v_s})_{s\le t}$. The base is the seed. Given this convergence, boundedness and the triangular-array multivariate CLT for the branch sums give a centered Gaussian limit for $(H^s)_{s\le t}$, independent of the seed, with covariance $q_{\min(s,u)}^{k-1}$ at $s,u$. Its successive increments are independent. The factors $c_s$ turn their variances into $v_{s+1}-v_s$. This proves the induction, including the full root with $d$ summands. There is no growing-depth CLT.

## 4. Score at one clause

On its tree, remove clause $a$ and write $P_{-i}^t=\prod_{j\in a\setminus i}m_{j\to a}^t$, $P_{-i}^{-1}=0$. The difference at the endpoint is exactly

$$
X_i^T-X_{i\to a}^T=\frac{J_a}{\sqrt d}
\sum_{t<T} c_t(P_{-i}^t-P_{-i}^{t-1}).
$$

Expand the product of the $k$ full terminal means to first order in these differences. The uniform remainder is $O_{k,T,\mathbf q}(1/d)$. The constant term disappears against $J_a$. In the term for endpoint $i$, the derivative is independent of the other branches, whose factors give the $(k-1)$st power of their pair moment. Consequently

$$
\lim_{d\to\infty}\lim_{m\to\infty}\sqrt d\,\mathbb E R
= k\sqrt{2/\pi}\sum_{t<T}
\sqrt{(v_{t+1}-v_t)(q_t^{k-1}-q_{t-1}^{k-1})}=:F_k(\mathbf q).
$$

The factors are increments on **adjacent** grid intervals. Independent rounding preserves the multilinear expectation since each clause has distinct variables.

## 5. Node AMP and why it has the same score

Use $\|y\|_{1,n}=n^{-1}\sum_i|y_i|$. Define the signed tensor contraction and time weights by

$$
G_i(y)=d^{-1/2}\sum_{a\ni i}J_a\prod_{j\in a\setminus i}y_j,\quad
w_{t,t-1}=c_{t-1},\quad w_{t,l}=c_l-c_{l+1}\ (0\le l<t-1).
$$

The actual node recursion, with all sums empty at $t=0$, is

$$
Y_i^t=S_i+\sum_{l<t} w_{t,l} K_i^l,\qquad y_i^t=f_t(Y_i^t),
$$

$$
K_i^t=G_i(y^t)-\sum_{l<t}w_{t,l}(k-1)\sqrt{2/\pi}\,q_l^{k-2}\,y_i^l .
$$

Use independent rounding of $y^T$ as above. For a fixed grid the iteration cost is linear in the graph size in real arithmetic, with a constant depending on the grid and $k$. The second term is the Onsager correction. We verify the equivalence at the scale of the claimed advantage.

**Approximate recursion for the full variables.** The telescoped identity is $X_i^t=S_i+\sum_{l<t}w_{t,l}H_i^l$. For each incidence, the directed and full fields differ by $O(1/\sqrt d)$ uniformly, as in `4, even off a tree. Expand $G_i(m^t)$ around the directed inputs of each clause. The first-order term has $J_a^2=1$. Replacing $m_{i\to a}^l$ there by $m_i^l$ contributes $O(1/\sqrt d)$ after summation. This gives

$$
H_i^t=G_i(m^t)-\sum_{l<t} w_{t,l} m_i^l B_i^{t,l}+O(d^{-1/2}),
$$

$$
B_i^{t,l}=\frac1d\sum_{a\ni i}\sum_{j\in a\setminus i} f_t'(X_{j\to a}^t)
\prod_{r\in a\setminus\{i,j\}}m_{r\to a}^t m_{r\to a}^l .
$$

The remainder follows from $d$ product expansions with second-order error $O(1/d)$ and an outside $1/\sqrt d$. On a tree $B_i^{t,l}$ averages $d$ independent bounded branch terms. Its variance is $O(1/d)$ and its mean tends by `3 to $(k-1)\sqrt{2/\pi}\,q_l^{k-2}$. The expected normalized absolute error of this replacement thus tends to zero in the stated order of limits. Uniform boundedness handles the exceptional neighborhoods.

**Uniform continuity with random signs.** A worst-case deterministic Lipschitz constant growing as $\sqrt d$ would not suffice. Conditional on any such regular hypergraph, with probability at least $1-e^{-\Omega_k(n)}$ over the signs there is a constant $C_k$ independent of $d,n$ such that for all $y,z\in[-1,1]^n$

$$
\|G(y)-G(z)\|_{1,n}\le C_k\sqrt{\|y-z\|_{1,n}},\qquad
\sqrt d\,|R(y)-R(z)|\le C_k\sqrt{\|y-z\|_{1,n}}.
$$

For sign vectors $y,z$ differing on $r$ coordinates, at most $dr$ clauses contribute. For any sign vector $u$ the unnormalized sum $\sqrt d\,u\cdot(G(y)-G(z))$ is a sum of independent signs times coefficients bounded by $2k$. With probability at least $1-2\exp[-M^2 n/(8k^2)]$ its absolute value is at most $M\sqrt{drn}$ for $r>0$. Take a union over at most $8^n$ triples with $M$ sufficiently large and maximize over $u$. The score follows in the same way with coefficients bounded by 2 before division by $m=nd/k$. For vectors in the cube couple the two roundings with one shared uniform per coordinate, independent between coordinates. Multilinearity gives the desired left sides by convexity and the mean Hamming distance is $n\|y-z\|_{1,n}/2$. Apply Jensen to the square root. This uniform event allows data-dependent iterates.

Now induct on $t$. The full and node means agree at step zero. The two bounds, the approximate recursion, bounded means, and Lipschitz continuity of every fixed $f_t$ show that the expected normalized absolute discrepancies of the fields and means vanish in the iterated limit. More explicitly, the contraction error in the new $K$ is bounded in expectation by $C_k$ times the square root of the preceding mean discrepancy, plus a vanishing error. The other terms are finite linear combinations of earlier discrepancies and the errors in $B$. The exceptional signs cost at most $O_{k,T,\mathbf q}(\sqrt d)$ times their probability at fixed $d$. The uniform score estimate therefore transfers `4 to the node recursion after rounding in expectation. For fixed $d,T$ a local tree limit also exists directly for the node recursion. Finite precision poses no asymptotic requirement in $m$ for fixed $d,T$: clip and round Gaussian seeds in mean absolute error and approximate the smooth bounded functions uniformly on the resulting compact ranges. The finite deterministic Lipschitz constants at that $d,T$ permit arbitrarily small changes in the expected score.

## 6. Analytic gap for all even arities from four up

Take $q_t=(t+1)/(T+2)$. In `4 the adjacent-interval Riemann sums converge as $T\to\infty$ by continuity of both derivatives and of the square root, to

$$
F_k=k\sqrt{k-1}\int_0^1 q^{(k-2)/2}\sqrt{\cos(\pi q/2)}\,dq.
$$

We have $\cos(\pi q/2)\ge(1-q)(1+9q/16)\ge(1-q)(1+q/4)^2$. For the first inequality the difference vanishes at both ends, its second derivative $9/8-(\pi^2/4)\cos(\pi q/2)$ increases through zero, and its first derivative starts positive and ends at $25/16-\pi/2<0$. Thus the difference increases then decreases. It follows that

$$
F_k\ge k\sqrt{k-1}\,\mathrm B(k/2,3/2)\left(1+\frac{k}{4(k+3)}\right)
\ge\frac{128\sqrt3}{105}>2.1.
$$

Here $\mathrm B$ denotes the beta integral. The first factor including the beta function has ratio $\frac{k+2}{k+3}\sqrt{(k+1)/(k-1)}>1$ from $k$ to $k+2$, and the last parenthesis increases. The minimum at $k=4$ gives the displayed value. Fix a sufficiently fine finite grid for each $k$ **before** sending size and then degree to infinity. This proves the claim.

## Interpretation

The [original comparison, `IV.A](https://arxiv.org/abs/2509.14509) discusses numerical algorithmic Parisi constants and a possible extension of AMP performance to Gallager instances. [Local algorithms for sparse CSPs](https://arxiv.org/abs/2310.01563) develop the related high-degree message-passing framework. Here we use an explicit, possibly suboptimal Gaussian sign process and prove the response on the colored regular tree. We compare to the actual cutoff model in expectation, without identifying a sharp overlap-gap threshold or transferring an unproved numerical optimum. The separate Poisson comparison in Theorem IV.5 and Proposition IV.6 of the original comparison is not claimed as new.
