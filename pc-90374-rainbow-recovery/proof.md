# Recovering a radial index from an unlabeled list of rainbow angles

Denis Titov · Independent researcher · PC-90374

## 1. Answer

Use the class, stationary minima and folded angles of [PC-90374](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90374), posed by [Zhang and Cui, issue 3362](https://github.com/OpenRSI-Foundation/physics-commons/issues/3362). With no labels, for any sequences of admissible profiles $g_N,h_N$ one has
$$
 \sum_{j=1}^N |\theta_{g_N,[j]}-\theta_{h_N,[j]}|\longrightarrow 0
 \quad\Longrightarrow\quad
 \|n_{g_N}-n_{h_N}\|_{\infty,[0,1]}\longrightarrow0. \tag{1}
$$
The same implication holds on every subsequence. In particular the answer is **yes**, including for any maximum error $o(1/N)$. This is a consistency statement. It does not supply a reconstruction rate or decide the endpoint $C/N$.

The proof uses two auxiliary facts proved here in [Optics](optics.md) and [Separation](separation.md). The key is to difference the observed counting measures before passing to limiting profiles. Two shifts remove both long rotations even when the slopes depend on $N$. The remaining finite-list matching problem has a summable error and can be tested at scales of our choice.

## 2. Limiting profiles and differences

Argue by contradiction along a subsequence with a fixed positive lower bound on the physical index gap. By [Optics](optics.md) pass to limits $g,h$ with $n_g\ne n_h$. For $g$ write the normalized unfolded angles in turns as
$$
 y_p=pa+e(p),\qquad a=T_g(0)/\pi,\qquad e(p)=-c/p+O(|p|^{-3}),\qquad c>0.
$$
For $h$ use $z_q=qb+f(q)$ and coefficient $d>0$. Extend the indices by oddness to $|p|,|q|\ge2$. Both $a,b$ belong to $(0.22,0.24)$ and $0.9<c/d<1.1$. The tails are analytic odd functions of the reciprocal index. Equality of the slopes and of the two analytic correction germs implies $g=h$.

On the unit circle let $S_v$ translate atoms forward by $v$, and $D_v=1-S_v$. Let $\mu_M(g)$ place a unit atom at every $y_p$ with $2\le |p|\le M$, including multiplicities. Use the analogous notation for any profile. On signed measures of total mass zero use the norm
$$
 \|L\|_*=\sup_{\mathrm{Lip}(\phi)\le1} |L(\phi)|
$$
with circular distance. We allow its completion. Translation is isometric and each difference has norm at most two. For integer atoms, this norm is the least total cost of pairing positive copies to negative copies, keeping even coincident copies. Indeed finite transport duality gives the Lipschitz formula by the triangle inequality, and a minimizing doubly stochastic assignment can be taken to be a permutation. Equivalently, decompose any fractional assignment into permutations and take the cheapest one.

Write $a_N,b_N$ for the parameters of the moving profiles. Each folded angle gives the two signed points at plus and minus that angle divided by $2\pi$, also at a fold endpoint. Hence (1)'s hypothesis implies
$$
 \|D_{a_N}D_{b_N}(\mu_{N+1}(g_N)-\mu_{N+1}(h_N))\|_*=o(1). \tag{2}
$$

For a fixed profile set $E_M(g)=\delta_{y_{-M}}-\delta_{y_M+a}$. Direct cancellation gives
$$
 D_a\mu_M(g)-E_M(g)=
 \delta_{y_2}-\delta_{y_{-2}+a}
 +\sum_{p\in\{-M+1,\ldots,-2\}\cup\{3,\ldots,M\}}
 (\delta_{y_p}-\delta_{y_{p-1}+a}). \tag{3}
$$
Each summand costs $|e(p)-e(p-1)|$ or less. This is uniformly $O(|p|^{-2})$ in the tail, by the uniform expansion. Thus the right side tends to a functional $L_g$ with error $O(1/M)$ uniformly over profiles. For the moving profiles the same expression at $M=N+1$ tends to $L_g$, by first fixing finitely many terms and then bounding the rest uniformly. Translations depending on $N$ pass to the limit by the same argument.

Take another subsequence along which the two outer atoms of each $E_{N+1}$ converge, giving signed endpoint measures $E_g^*,E_h^*$. Equation (2) becomes
$$
 D_b(L_g+E_g^*)=D_a(L_h+E_h^*).
$$
In particular, for **every** sufficiently large auxiliary integer $M$,
$$
 \| D_aD_b(\mu_M(g)-\mu_M(h))+B_M\|_*\le C/M,\tag{4}
$$
where $B_M=D_b(E_g^*-E_M(g))-D_a(E_h^*-E_M(h))$ consists of at most 16 signed unit atoms. No rate of convergence of $a_N,b_N$ was used.

## 3. If at least one limit rotation is irrational

Interchange the profiles if necessary so that $a$ is irrational. Fix a small $\tau>0$ with $\tau<c/8$. Choose $\delta>0$ sufficiently small and $K>2$ sufficiently large as quantified below. Use the arbitrarily large good scales $P$ in the [separation lemma](separation.md), with $M=\lfloor KP\rfloor$. Treat the unshifted $g$ copies with $P\le p\le2P$ as distinguished positive copies in (4). At most
$$
 16 + 8\delta P + O(1)+2CP/(K\tau) \tag{5}
$$
can be paired to endpoints, to indices of magnitude below $\delta P$, or at distance greater than $\tau/P^2$. Indeed each underlying index has at most four shifted copies per profile, and the total cost bounds the last count. Choose $\delta$ and then $K$ so the proportion discarded is below $1/5$ for large $P$.

The remaining negative copies are of four types.
* A $g$ copy shifted by $a$ or $b$.
* An $h$ copy shifted by zero or by $a+b$.

For a $g$ copy shifted by $a$, the separation lemma with second rotation $a$ and shift $(i,j)=(1,0)$ leaves only $q=p-1$ outside $o(P)$ exceptions. This has distance at least $c/(5P^2)$ for large $P$. For a $g$ copy shifted by $b$, the following separate constant-shift argument gives the same exclusion outside $o(P)$ exceptions.

Here is the constant-shift detail, so it does not require $b$ to be an integer multiple of $a$. For a match with a fixed nonzero circular shift $v$ we need
$$
 \|(p-q)a-v+e(p)-e(q)\|\le\tau/P^2 .
$$
The spacing bound (3) of [Separation](separation.md) leaves boundedly many values of $k=p-q$ since $\|ka-v\|=O(1/P)$. If one value covers a positive fraction and $|k|\to\infty$, multiply by $P^2/k$ after taking the representative of $ka-v$ near zero. Then $c/[x(x-k/P)]$, $x=p/P$, must be within $O(1/|k|)$ of one constant. Passing to a subsequence where $k/P$ and that bounded constant converge gives a nonconstant rational function equal to a constant at infinitely many $x$. This is impossible, also for negative $q$, since $|x-k/P|\ge\delta$. A bounded $k$ must on a subsequence be fixed with $ka=v$ modulo one. It is nonzero, giving the same lower bound $c/(5P^2)$ from the expansion. This proves the assertion for both shifts without restricting $b$.

For the two $h$ types apply the separation lemma to each separately. At least $(4/5-o(1))P$ indices must therefore satisfy for some $q$ and $i=0$ or $1$
$$
 (p-i)a-(q+i)b\in\mathbb Z,\qquad p-i=(c/d)(q+i). \tag{6}
$$
If $c/d$ is irrational this is impossible. Otherwise the integer pairs $(u,v)$ with $u=(c/d)v$ and $ua-vb\in\mathbb Z$ form either the zero group or a cyclic group generated by $(L,D)$ with $L,D>0$. By (6) it is nonzero. All the matched $p$ in (6) belong to at most two residue classes $0,1$ modulo $L$. As $2/3<4/5$, this forces $L\le2$. Since $0.9<L/D<1.1$, $D=L$. Now $L(a-b)$ is an integer of magnitude below one. Thus
$$
 a=b,\qquad c=d. \tag{7}
$$

## 4. Recovering the whole germ in the irrational case

If the germs differ, write $e(p)-f(p)=A_r p^{-r}+O(|p|^{-r-2})$, where $r\ge3$ is odd and $A_r\ne0$. The **undifferenced** difference $\mu_M(g)-\mu_M(h)$ now tends in the same norm to $U$ with error $O(M^{1-r})$, by matching equal indices. Equation (4) still identifies $D_a^2U$ up to a fixed finite signed measure. Indeed $E_M(g)-E_M(h)\to0$ by direct matching, so $B_M\to B=D_a(E_g^*-E_h^*)$. Hence
$$
 \|D_a^2(\mu_M(g)-\mu_M(h))+B\|_*\le C_r M^{1-r}. \tag{8}
$$
This step gives the higher precision. Using the earlier $1/M$ estimate alone would not suffice.

Repeat the selection with tolerance $\tau_r/P^r$ where $0<\tau_r<|A_r|/2^{r+1}$. The bad-cost count is at most $2^{r-1}C_r P/(K^{r-1}\tau_r)$. Choose fresh fixed $\delta,K$ so a positive fraction remains. The separation lemma with equal slopes and leading coefficients forces $q=p-k$ outside $o(P)$ exceptions for each negative type, where $k=1$ for either shifted $g$ copy and $k=0,2$ for the $h$ copies. The nonzero offsets give a gap of order $P^{-2}$. At offset zero the gap is at least $|A_r|/(2^{r+1}P^r)$ for large $P$. No type can supply that positive fraction. The germs agree, contradicting the distinct profiles.

## 5. Two rational limiting rotations

The argument only assumes **the limits** $a,b$ are rational. Let $G$ be the finite subgroup they generate. There is a subsequence of (4) along which $B_M$ tends to a finite signed measure supported on $G$ and finitely many additional points. Off $G$ the shifted lists are locally finite because the corrections tend to zero. Testing (4) by Lipschitz functions on compact subarcs away from $G$ proves equality of the two doubly differenced infinite lists there up to those finitely many extra atoms.

Consider sufficiently short open intervals immediately to the left of **all** points in $G$, omitting their endpoints. They can be chosen disjoint, to exclude the extra atoms and any fixed finite prefix, and so that only large positive indices contribute. Indeed $e(p),f(p)$ are eventually negative and strictly increasing to zero for $p>0$, while the negative indices approach from the right. First bound the tails by less than a quarter of the grid spacing, then shrink the intervals past all exceptional points. Use the same length on every interval.

At any fixed signed displacement in this range, a profile has at most one index with that displacement. Its four copies have nonzero signed pattern on the grid, a translate of
$$
 \delta_0-\delta_a-\delta_b+\delta_{a+b}.
$$
The positive coefficient at zero cannot cancel within this pattern. Therefore the two sets of such displacements coincide, and the corresponding patterns agree. Ordered strictly increasing cofinite tails give $e(p)=f(p+k)$ for a fixed integer $k$ and every sufficiently large $p$. Comparing $1/p$ and $1/p^2$ gives $c=d$ and $k=0$. By analyticity the germs agree. The equality of the patterns now implies $p(a-b)$ modulo one is in $\{0,a+b\}$ for every sufficiently large $p$, by looking at the positive copy at $pa$. The subgroup generated by $a-b$ thus has size at most two. Since $|a-b|<0.02$, $a=b$.

Both cases force equality of the limiting indices and prove (1). If the supremum in the question failed to tend to zero, a violating sequence of pairs with a gap bounded below could be chosen along a subsequence. Its total error is at most $N^{-\epsilon}$, contradicting (1).
