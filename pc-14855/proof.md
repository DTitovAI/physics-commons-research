# A finite-population improvement for the disjoint comparisons on the four-rim wheel

Denis Titov · [PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855) · partial result

## Statement

Use the hub $0$ and rim $1234$ in cyclic order. With independent uniform spins on $S^2$ write $U$ for the expectation of the product of powers of $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$. Label the powers by

| edge | 01 | 23 | 12 | 41 | 02 | 04 | 03 | 34 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| power | $a$ | $b$ | $A$ | $D$ | $p$ | $z$ | $q$ | $C$ |

Take $A,D,q,C$ positive integers, $p,z$ nonnegative integers, $0\le b<b'$ integers and $a\ge0$ real. Put
$$
 N=A+D+p+z+q,\qquad M=\min(A+D,p+z+q),\qquad
 \rho=\frac{Ap}{A+p}+\frac{Dz}{D+z}.
$$
Here $N$ counts **all** positions. Then
$$
 U(a+1,b')U(a,b)>U(a,b')U(a+1,b)
 \quad\text{if}\quad
 a\ge M-2\rho-\frac{(M-4)_+^2}{N}. \tag{1}
$$
The case $M=1$ holds without restriction. The criterion below using two finite means can be stronger. All eight disjoint spoke and rim comparisons follow by relabeling in the corresponding ranges. The other twenty local comparisons were addressed by [#10487](https://github.com/OpenRSI-Foundation/physics-commons/issues/10487) and the spoke case also by [#9210](https://github.com/OpenRSI-Foundation/physics-commons/issues/9210). We do not settle all backgrounds.

**Scale of the improvement.** The subset bound $a\ge M-2\rho$ in [the earlier proof, §§4–5](https://github.com/JD-AI-Research-Labs/physics-commons-pc14855/blob/54c57e8ea4f54f64b5cfbafe738a753fd4b237b9/shuffle.md) gains a term of order $M$ when the two totals are comparable. For instance take $A=D=q=2r$, $p=z=r$, any $C\ge1$. Then $N=8r$, $M=4r$, $\rho=4r/3$. For all integers $r\ge6$, (1) covers every $a\ge0$ and every $b<b'$, including $C=1$. Indeed $4r/3\le(4r-4)^2/(8r)$. At $a=0$ the earlier geometric sum test has ratio $2/3$ and already exceeds one through $k=3$. The earlier $M-6$ test also misses this case, and fixing $C=1$ falls outside a common comparable large scale for $A,D,q,C$. These are comparisons with specific sufficient tests. No claim that all other prior criteria are subsumed is intended.

## Full lattice inequality on explicit boxes

For any integer $n\ge15$ and **every** two exponent vectors $v,w\in\{n,\ldots,5n\}^8$ one has
$$
 U(v\vee w)U(v\wedge w)\ge U(v)U(w).
$$
The [earlier large-power theorem](https://github.com/JD-AI-Research-Labs/physics-commons-pc14855/blob/54c57e8ea4f54f64b5cfbafe738a753fd4b237b9/high.md) covers any fixed aspect ratio above an unspecified scale. Here we give a numerical starting point at aspect ratio five. No optimality of 15 is claimed.

Indeed, put $J_1=A+D$, $J_2=p+z+q$. In a disjoint comparison $a\ge n$, $M\ge4$, and (1) follows if
$$
 G=(n+2\rho)(J_1+J_2)-(J_1+8)J_2+16\ge0,
$$
since $MN-M^2=J_1J_2$ and $M\le J_2$. This expression is separately concave in each of $A,D,p,z,q$. For instance $ApN/(A+p)=Ap+(D+z+q)Ap/(A+p)$, separately concave in $A,p$ and affine in the other three variables. The second term in $\rho N$ works identically and the remaining terms are separately affine. It suffices to check the 32 corners.

Write a corner as $n$ times $(A_0,D_0,p_0,z_0,q_0)\in\{1,5\}^5$, using subscript zero also for the resulting totals and $\rho_0$. Then $G=c n^2-8J_{2,0}n+16$, where $c=(1+2\rho_0)(J_{1,0}+J_{2,0})-J_{1,0}J_{2,0}$. The short exact loop in the check takes the minimum of $225c-120J_{2,0}+16$ over these corners. It is $1$, attained at $(5,5,1,1,5)$. At each corner this gives $15c\ge8J_{2,0}-1$, so $30c>8J_{2,0}$. All the quadratics increase from 15 on.

Apply (1) to all eight relabelings, and the previously proved other twenty comparisons cited above. Each elementary square in the box has nonnegative mixed increment of $\log U$. Sum single-coordinate increments adding the positive part of $v-w$ in the same order from $v\wedge w$ and from $w$. The latter sum dominates, which proves the assertion. The same corner test with the appropriate lower bound on $a$ works on rectangular boxes with $M\ge4$ throughout, provided every disjoint pair passes it.


## Input and the two finite means

We use §§1–3 and equation (9) of the [fixed shuffle proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc14855/blob/54c57e8ea4f54f64b5cfbafe738a753fd4b237b9/shuffle.md). We spell out the input to specify where the new argument starts.

There are three blocks of $K=A+p$, $J=D+z$, and $q$ positions. Choose independent uniform subsets of sizes $A,D,0$ respectively. Complement all positions if necessary so the total selected is $M$. For indices $i,j$ apply a uniform permutation of the first $i$ sites of the first block, the first $j$ of the second and the entire last block together. Denote the permuted law by $\nu_{ij}$. Take two independent sets from that law **at the same indices**, and write $V$ for their overlap. Let $c_k(i,j)=\mathbb E\binom Vk$.

Average over indices with probabilities proportional to
$$
 \binom Ki\binom bi\binom Jj\binom Cj/(q+i+j+1).
$$
Write $c_k(b)$ for this average. By the cited representation, for a positive factor $F_b(1)$ independent of $a$,
$$
 W_b(a)=\frac{U(a,b)}{F_b(1)}
 =\sum_{k=0}^M c_k(b) B_k(a),\qquad
 B_k(a)=\int_0^1 x^{a+M-k}(1-x)^k\,dx .
$$
This is the integrated expansion of $\mathbb E x^{M-V}$. The indices can be coupled coordinatewise increasingly as $b$ increases. Indeed the marginal likelihood ratio in $i$ is increasing and the conditional likelihood ratio in $j$ upon raising $i$ by one is proportional to $(q+i+j+1)/(q+i+j+2)$. One can use quantile coupling first in $i$, then in $j$. The event of an increase of $i$ with both $j=0$ has positive probability by using independent uniform quantiles. All parameters are finite.

For any nonzero nonnegative vector $v=(v_k)_{k=0}^M$ let $\mu(v)=\sum k v_k/\sum v_k$. Define
$$
 u_k=c_k(0,0)B_k(a),\qquad
 v_0=0,\quad v_1=1,\qquad
 v_{k+1}=v_k\,\frac{k+1}{k}\,
 \frac{(M-k)^2}{(N-1-k)(M+a-k)}
 \quad(1\le k<M).
$$
Here $c_k(0,0)$ refers to **no shuffling**. It need not equal the average at $b=0$. The more precise sufficient criterion is
$$
 \mu(u)<\mu(v). \tag{2}
$$
In particular these two means do not involve either $b$ or $C$.

## Loss under a single enlargement

For any law $\nu$ on $M$-subsets write $f_k(S)=\nu\{B:S\subset B\}$ at level $|S|=k$. Independence of the two draws gives $c_k=\sum_S f_k(S)^2$ with counting measure. Enlarging the permutation set $H$ by one fresh site $x$ projects $f_k$ orthogonally onto the functions invariant under permutations of $H\cup\{x\}$. Since $f_k$ is already invariant under permutations of $H$, the projection applied to it is the average of the identity and the transpositions $(x,y)$ over $y\in H$. The drop is therefore
$$
 \Delta_k=\frac{1}{2(|H|+1)}\sum_{y\in H}\|f_k-(x,y)f_k\|^2.
$$

For fixed $y$, outside $x,y$ define
$$
 h_t(T)=f_{t+1}(T\cup\{x\})-f_{t+1}(T\cup\{y\}),\qquad |T|=t.
$$
The squared norm in the preceding sum is $2\|h_{k-1}\|^2$. These are inclusion vectors of a **signed** measure on $(M-1)$-subsets of $N-2$ sites, obtained by subtracting the two singleton occupancy alternatives. Hence for $1\le k<M$,
$$
 (M-k) h_{k-1}(T)=\sum_{s\notin T\cup\{x,y\}} h_k(T\cup\{s\}).
$$
There are $N-1-k$ summands. Squaring by Cauchy-Schwarz and summing counts each child $k$ times. This proves
$$
 \Delta_{k+1}\ \ge\ \frac{(M-k)^2}{k(N-1-k)}\,\Delta_k. \tag{3}
$$
No common sign of the residuals was assumed. The coefficient in (3) is attained for a single pair with a constant residual on each level, for instance for the uniform law conditioned to include $x$ and omit $y$ and the swap of just those two positions.

By telescoping coordinatewise and averaging, (3) holds both for losses from no shuffling to the index law at $b$ and for losses from the law at $b$ to the law at $b'$. The latter has a positive level-one drop because at $j=0$ every increase in $i$ mixes a site with a block whose mean occupancy differs by $(A/K)q/(q+i)$ in absolute value.

All such losses have $\Delta_0=0$. Since $B_{k+1}/B_k=(k+1)/(a+M-k)$, the ratios $\Delta_kB_k/v_k$ increase weakly on $k\ge1$. Thus for every nonzero loss its weighted mean index is at least $\mu(v)$, by nonnegative covariance with an increasing function. If (2) holds, removing the first loss from $u$ can only lower the mean. Removing the second strictly lowers it. The remaining vectors have positive sum since their zeroth entries stay positive. Now
$$
 \frac{W_b(a+1)}{W_b(a)}=
 \frac{a+M+1-\mu((c_k(b)B_k(a))_k)}{a+M+2}.
$$
The ratio increases strictly, proving the comparison under (2). This argument also handles $M=1$ immediately.

## A closed sufficient threshold

The unshuffled overlap $V$ is a sum of independent hypergeometric counts and possibly a constant. Its generating polynomial has only real nonpositive roots. In detail, for a block of size $s$ and chosen size $t$, condition on the first chosen set. The polynomial is proportional to $[y^{s-t}]\,(y+z)^t(y+1)^{s-t}$ in the generating variable $z$. For $\operatorname{Im} z>0$ the roots in $y$ lie below the real axis except possibly at $-1$. By Gauss-Lucas, after any number of derivatives up to $s-t$, zero cannot be a root, since the initial convex hull excludes zero. This proves the claim, also valid for deterministic blocks. Thus the polynomial $\mathbb E(1+x)^V$ has nonnegative coefficients and only real roots. By Newton's inequalities $c_k(0,0)/\binom Mk$ is log-concave. Moreover $\mathbb EV=M-\rho$ by counting the expected difference block by block. It follows that
$$
 \frac{u_{k+1}}{u_k}\le
 \frac{M-\rho}{M}\frac{M-k}{a+M-k}\le \lambda=\frac{M-\rho}{a+M}.
$$
When $\lambda<1$ this gives $\mu(u)<\lambda/(1-\lambda)$ by finite truncation of a geometric sequence ($\lambda>0$ here).

Put $B(k)=(M-k)^2/[(N-1-k)(M+a-k)]$ for $1\le k<M$, and $B(M)=0$. We have $B(k)\le 1/2$ since $N\ge2M$. The recurrence for $v$ gives
$$
 \frac{\mu(v)-1}{\mu(v)+1}=\frac{\sum_{k=1}^M(k+1)v_k B(k)}{\sum_{k=1}^M(k+1)v_k}.
$$
Under the latter weights $(k+1)v_k$ the mean of $k$ is at most four. Indeed the likelihood ratio against $k(k+1)2^{1-k}$ on all positive integers is nonincreasing, and the reference mean is four by summing the geometric derivatives. The right side is at least
$$
 t_*=\frac{(M-4)_+^2}{N(M+a)}
$$
by $B(k)\ge(M-k)^2/[N(M+a)]$ and Jensen's inequality. Consequently $\mu(v)\ge(1+t_*)/(1-t_*)$. The condition $\lambda\le(1+t_*)/2$ is exactly (1), and $t_*<1$. This proves (2) in that range.

## An obstruction and what remains

One cannot simply impose a likelihood ratio on the **actual** inclusion coefficients for every fixed index step. For $(A,p,D,z,q)=(2,18,10,3,19)$, $j=4$, write $a_k=c_k(19,4)$ and $b_k=c_k(20,4)$. Then
$$
 a_6 b_5-a_5 b_6=-\frac{623125242726024069}{5248468525857617203000}<0.
$$
The exact check uses the inclusion counts and also verifies (3). This sign concerns a proposed proof condition only. For another limitation let $A=D=n$, $p=z=1$, $q=2n-2$, $a=0$, $C=1$. Then $M=2n$, the unshuffled difference is at most two, so $\mu(u)\ge (M+2)/4-1$ by the ratio identity and $W(a+1)/W(a)\le3/4$ for that initial law. Meanwhile $\mu(v)\le3$ by comparison to $k2^{1-k}$. Thus (2) fails for large $n$. Establishing the full conjecture by this route would require information about the actual losses beyond the universal one-step bound. Neither example disproves the original inequality.

