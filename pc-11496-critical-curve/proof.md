# A terminating algorithm for the critical density of symmetric activated random walk on the line

## 1. Finite bounds and stopping guarantee

Take unit total jump rate, symmetric nearest-neighbour jumps, independent Poisson initial counts, and $0<\lambda<\infty$. Write $p=\lambda/(1+\lambda)$. All the coefficients below come from **finite** absorbing chains. The algorithm uses neither the speed of layer percolation nor unknown concentration constants.

In the interval $[1,n]$ start one active per site and kill jumps out. Let $S_n$ be the final number of sleepers, $C_n(z)=\mathbb E z^{S_n}$. Define
\[
 l_n=\frac{C'_n(1)}{n+1},\qquad z_k=1+1/k,\qquad
 u_{nk}=\min\left(1,\frac{\log((n+1)C_n(z_k))}{n\log z_k}\right).
\]
Then the critical mean is
\[
 \boxed{\quad\zeta_c(\lambda)=\sup_n l_n=\inf_{n,k}u_{nk}.\quad}       \tag{1}
\]
At each stage $m\ge1$ the running bounds are
\[
 L_m=\max_{1\le n\le m} l_n,\qquad U_m=\min_{1\le n,k\le m}u_{nk},
 \qquad L_m\le\zeta_c(\lambda)\le U_m.                              \tag{2}
\]
**Partial result.** For computable $\lambda>0$ and rational $\epsilon>0$, Section 4 gives a terminating algorithm returning rational endpoints $L,U$ with $L\le\zeta_c(\lambda)\le U$ and $U-L<\epsilon$. It also gives a finite enclosure for the whole compactified curve. The explicit formula or closed equation requested in PC-11496 remains open.

A finite definition of the polynomials is as follows. A state has entries $-1$ for sleeping, $0$ for vacant, or a positive active count, with total absolute mass at most $n$. Use the leftmost active site. A singleton sleeps with probability $p$ and otherwise jumps. With company, skip ineffective sleeps and jump. Choose either direction with probability $1/2$, waking a sleeper on arrival. Write $T$ for transitions between active states and $R$ for transitions from them to stable states. If $e$ selects the all-ones start and $v_z(b)=z^{\sum|b_i|}$ on stable states, use
\[
                    C_n(z)=e^T(I-T)^{-1}R v_z .
\]
Legal order independence gives the desired law. For $p<1$ forcing successive jumps to the left empties the interval in at most $n^2$ steps with probability bounded below at fixed $n,p$. This proves invertibility. The coefficients are rational functions of $p$ with rational coefficients.

## 2. Finite inequalities

Write $\rho=\zeta_c(\lambda)$. We use three existing inputs.

* The wired sampler of Levine and Liang and the density theorem of Hoffman, Johnson and Junge give $S_n/n\to\rho$ in probability and hence in mean. For every $a>\rho$ there are $c>0$ and $A<\infty$ with $\Pr(S_n>na)\le A e^{-cn}$. This uses their Theorem 1.1 and Section 8.3.1, especially Proposition 8.6. The identification with the fixed-energy threshold is essential. No infinite stationary local limit is assumed.
* Forien, Proposition 1, gives $S_{n+m+1}\succeq S_n+S'_m$ with independent summands (stochastic domination). Iterating through $r(n+1)-1$ sites, dividing the mean by that length and sending $r$ to infinity proves $l_n\le\rho$. The spare site avoids any dependence on a stronger finite diversion theorem.
* Shmalo's determinant comparison, Theorem 1.1, gives $\det(I-P)\pi_P(E)\le\det(I-Q)\pi_Q(E)$ for transient finite jump kernels $0\le Q\le P$ with the same positive sleep rates and the one-active-per-site sampler. It applies also to expectations of nonnegative functions by addition over atoms.

Cut $rn$ sites into $r$ consecutive intervals of $n$ sites, diverting every crossing jump to the sink. The resulting $Q$ is block diagonal, and the cut samplers are independent. The uncut path determinant on $j$ sites is $D_j=(j+1)2^{-j}$ by $D_0=D_1=1$ and $D_j=D_{j-1}-D_{j-2}/4$. Consequently for **every** $z>1$,
\[
 z^{\mathbb E S_{rn}}\le C_{rn}(z)
 \le\frac{(n+1)^r}{rn+1}\,C_n(z)^r.
\]
The first inequality is Jensen's. Divide logarithms by $rn\log z$ and send $r$ to infinity at fixed $n,z$. This proves
\[
                 \rho\le\frac{\log((n+1)C_n(z))}{n\log z}.           \tag{3}
\]
The factor $n+1$ pays for all the joins per block. Dropping it without a replacement would invalidate the argument.

## 3. Why the two tests meet

The lower bounds converge to $\rho$ by mean convergence. For the upper bounds take $\rho<a<b<1$, and choose **one** $k$ so large that $\log z_k<c$, with $c$ from the upper tail at $a$. Then
\[
 C_n(z_k)\le z_k^{an}+A e^{-cn}z_k^n\le (1+A)z_k^{an}.
\]
For this fixed $k$, the right side of (3) has limsup at most $a$, so it is eventually below $b$. If $\rho=1$ the clipping already settles the upper side. This proves (1). The finite bounds in (2) are nested, with $L_m\uparrow\rho$ and $U_m\downarrow\rho$. The individual estimates need not be monotone in the block length.

## 4. Exact stopping algorithm and the whole curve

For rational $p$ and positive rational tolerance $\epsilon$, start with $[0,1]$. Enumerate increasing squares $1\le n,k\le m$. Raise the lower endpoint by the $l_n$ using maxima. For the upper endpoint test rational grid points $a=j/h$ in $[0,1]$ with mesh smaller than $\epsilon/3$, keeping the smallest successful one seen, with 1 always available. The strict test is
\[
                     ((n+1)C_n(z_k))^h < z_k^{nj}.                   \tag{4}
\]
Use the same test for extra rational $z>1$ if desired. Stop once the endpoint difference is below $\epsilon$. Rational arithmetic suffices. By Section 3 every grid point strictly above $\rho$ and below 1 eventually succeeds. If $\rho<1$, choose for the termination proof the first grid point strictly above $\rho$. Its distance to $\rho$ is at most one mesh. It is eventually certified or is the endpoint 1. Meanwhile $L_m$ eventually exceeds $\rho-\epsilon/3$. If $\rho=1$, the lower bound alone suffices. The algorithm never needs to decide equality at the critical density. For computable real $p$ use outward rational bounds on the finitely many coefficients and strict inequalities with increasing precision, revisiting all earlier tests. Equivalently implement the following uniform version.

Couple all $p$ by the same jump arrows and a uniform random number in each gap just before a jump. With $j>0$ total inputs at a site the total number of emitted jumps after local stabilization is $j-\mathbf1\{U_j<p\}$, and with zero it is zero. This counts whether the gap before the $j$th jump contains a sleep. The response is nondecreasing in $j$ and nonincreasing in $p$. Iterating the arrival and response maps from zero gives the least jump counts: each round sends only legally possible jumps with the available inputs, and induction bounds the rounds by any stable counts. Thus the number lost at the sinks decreases weakly with $p$. Both $l_n$ and $u_{nk}$ increase weakly. At $p=0$ take $C_n=1$ and at $p=1$ take $C_n=z^n$. Continuity at 1 follows from the event that all $n$ sites sleep immediately, of probability $p^n$. At 0 the inverse exists. Formula (1) holds also at these endpoints with extended values 0 and 1.

The continuous lower maxima and upper minima over squares are nested, with difference tending down to zero everywhere on the compact parameter interval. In particular (1) gives continuity as a supremum and an infimum of continuous functions. One can construct a finite enclosure of the **whole curve** without knowing a modulus. At stage $m$, split $[0,1]$ into $2^m$ equal cells. In each cell use the lower maximum at its left end and the upper test at its right end with grid mesh below $\epsilon/3$. Stop when every width is below $\epsilon$. To see termination, the continuous gaps tend uniformly to zero by compactness. Fix a square with gap below $\epsilon/3$ and use uniform continuity of its upper envelope across sufficiently small cells. Enlarging the square preserves this bound and upward grid rounding costs at most one mesh. This also supplies an effective modulus by using two adjacent cells with sufficiently small widths.

## 5. Check and limits

For $\lambda=1/10$, $n=4$, exact elimination gives
\[
 l_4=229349344825845385387/1826136366817620201265,\qquad
                  [5C_4(8)]^{25}<8^{52}.
\]
Thus $0.125<\rho<0.52$ from just this example. The script checks these finite laws, a second legal order, Shmalo's independent no-exit formula and the cut inequality on each atom of every two-piece split up to four sites. The example illustrates certification. The method can be extremely expensive and does not give an elementary expression or a fast complexity bound.

## References and scope

* [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725) for the early questions. The algorithm gives a partial answer to [PC-11496](https://openrsi.foundation/openrsi-physics/commons/p/PC-011496/).
* [Levine and Liang](https://arxiv.org/abs/2110.14008), Theorem 1. [Hoffman, Johnson and Junge](https://arxiv.org/abs/2406.01731), Theorem 1.1 and Proposition 8.6. [Forien](https://arxiv.org/abs/2502.02579v2), Proposition 1.
* Y. Shmalo, [determinant comparison](https://doi.org/10.5281/zenodo.24995811), Theorem 1.1, and [high sleep rate](https://raw.githubusercontent.com/yspennstate/critical-density-activated-random-walk-high-sleep-rate/7b6f42d61c9e8d01ee2b0618bf958ccccbb3400d/paper/main.pdf), Proposition 1.2 for the test. The argument uses recent preprints. No frozen benchmark score is claimed.
* [Asselah, Rolla and Schapira](https://alea.impa.br/articles/v19/19-17.pdf) give small-rate bounds. [Taggi](https://arxiv.org/abs/2003.00932) already establishes continuity and slope control. Here compactness is used to produce terminating whole-curve enclosures.
* Related submissions [#7470](https://github.com/OpenRSI-Foundation/physics-commons/issues/7470) and [#7518](https://github.com/OpenRSI-Foundation/physics-commons/issues/7518) concern finite edge diversion and large deviations of windows. The finite state elimination code is adapted from the latter. The contribution here is the upper certificate from finite blocks and the terminating enclosure procedure for the whole curve. No new proof of the density theorem or determinant comparison is claimed.
