# Extremal Potts zeros at fixed corank in two edge-weight domains

## Result and attribution

Let $G$ be any finite loopless multigraph of corank $k=|E|-|V|+\#\mathrm{components}$. Write
$$
 Z_G(q)=\sum_{F\subseteq E}q^{\kappa(V,F)}\prod_{e\in F}(-b_e),
 \qquad \rho(G,b)=\max_{Z_G(q)=0}|q-1|.
$$
Here $\kappa$ counts components including isolates. At positive integral $q$, this sums over all colourings with each monochromatic edge contributing $1-b_e$ and other edges contributing 1, by expansion. The conventional Potts weight $v_e$ is $-b_e$. In particular $b_e=1$ gives the chromatic polynomial. Write $R_j$ for the chromatic radius of $K_{2,j}$.

**Theorem.** For all sufficiently large integers $k$ the maximum over graphs of corank $k$ and all the indicated edge weights is as follows.

1. **Real interval $0\le b_e\le1$.** The maximum equals $R_{k+1}\sim k/\log k$. Equality requires and is achieved by simple core $K_{2,k+1}$ with every core edge having $b_e=1$.
2. **Complex disk $|1-b_e|\le1$.** The maximum equals the unique $S_k>3$ satisfying
   $$
   \left(1+\frac4{S_k-3}\right)^k=S_k .
   $$
   In particular $S_k\sim4k/\log k$. Equality requires and is achieved by simple core $K_{2,k}$ with one additional edge joining the two distinguished vertices, every core edge having $b_e=2$.

The core convention is given below. The result is uniform in graph size and all edge weights, including weights that vary with $k$. The disk assertion concerns a complex polynomial domain. It does not model a positive Gibbs law for all those weights.

The first part implies the limit in [PC-8517](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8517), [Brown, Hickman, Sokal and Wagner, Conjecture 6.4](https://arxiv.org/pdf/math/0012033#page=23). **Prior result.** [Lluis Eriksson, *Chromatic roots at fixed corank*, 20 December 2026, Theorem 1](https://airr.science/papers/ARR-2026-5FDT2JYMVZ8R4BQ1/) already states the chromatic limit and eventual unweighted extremizer. We use the high-degree colour partitions, incident-edge count and local list comparison strategy in Sections 2–3 of that paper. Our proposed additions are extremality throughout the real interval even for arbitrarily small continuous weight changes, and the different exact extremizer in the complex disk. The proof supplies the weighted local estimate, controls the error relative to a possibly vanishing deficit and treats the phase obstruction when the extra edge is absent. No assertion of first solution of the unweighted limit, or of an all-$k$ result for [PC-8518](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8518), is made.

## 1. Candidate radii

Set $w=q-1$, $R=|w|$, $z=1/w$, and $L=\log k$. A common degree-two neighbour of a pair with incident parameters $x,y$ contributes
$$
 q-x-y+xy\quad\text{or}\quad q-x-y
$$
according as the two colours are equal or different. This follows by summing its colour. Thus in case 2, taking $x=y=2$ everywhere and extra edge multiplier $-1$ gives $Z=q[(q-1)(q-4)^k-q^k]$. The displayed equation for $S_k$ gives a root with $q=1+S_k$. The left side decreases from infinity to 1 and the right side increases. At $S=Ck/L$ with fixed $C>0$, the logarithm of the left side is $(4/C+o(1))L$, while $\log S\sim L$. Hence $S_k\sim4k/L$.

For case 1 put $N=k+1$ and $F(z)=-\log(1-z)=u(r,\theta)+iv(r,\theta)$ for $z=r e^{i\theta}$ near zero. All paths of length two with unit parameters give $Z=q[w^N+w(q-2)^N]$. Thus $z\exp(NF(z))=-1$ yields a root. Here is a short self-contained version of the sector argument used also in the companion calculation for PC-8516.

For $0\le\theta\le\pi/3$ there is, for all large $N$, a unique small solution $r(\theta)\in(0,1/4)$ of $Nu(r,\theta)=\log(1/r)$. Indeed $u_r=(\cos\theta-r)/|1-z|^2>0$, and $u(1/4,\pi/3)>0$. Also $u$ decreases with $\theta$ on $[0,\pi]$. Thus $r(\theta)$ increases continuously and tends uniformly to zero as $N$ grows. On the sector $v_\theta=r u_r>0$, $v_r=\sin\theta/|1-z|^2\ge0$. The function $\theta+Nv(r(\theta),\theta)$ increases from zero and exceeds $\pi$ at $\pi/3$, since $Nr(\theta)\to\infty$ uniformly by the defining equality and $u=O(r)$. Denote its crossing of $\pi$ by $\theta_*$, and put $r_*=r(\theta_*)$. Uniformly $u=r\cos\theta+O(r^2)$ and $v=r\sin\theta+O(r^2)$. The phase equality implies $\theta_*\to0$, and the modulus equality gives $Nr_*\sim\log(1/r_*)\sim\log N$ (take logarithms of $Nr_*\sim\log(1/r_*)$). Consequently $1/r_*\sim k/L$. We shall use
$$
 u_* = u(r_*,\theta_*)\sim r_*,\qquad
 v_* = v(r_*,\theta_*)=(\pi-\theta_*)/N\sim\pi/N. \tag{1}
$$
For $r\le r_*$ and $0\le\theta\le\pi$, we have $u\le u_*$ if $\theta\ge\theta_*$, and $0\le v\le v_*$ if $\theta\le\theta_*$. These comparisons follow from the preceding monotonicities. For $r<r_*$ the large-angle sector violates $\log(1/r)=Nu$, and on the small-angle sector $|\theta+Nv|<\pi$. Negative angles follow by conjugation in this real example. Thus $R_N=1/r_*$.

## 2. A weighted local estimate

Work in the disk domain, which contains the real case. On a simple graph $J$ of maximum degree at most $D$, single out $h$ named colours. At vertex $i$, assign each named colour $j$ a factor $p_{ij}$ of modulus at most 1, and all other colours factor 1. Denote the partition function by $Z(p)$. Write $a_i=\sum_j(1-p_{ij})$. We claim that for $Q=|q|\ge256(D+h+1)$ the function does not vanish. For a change to one entry at $i$, one can write
$$
 \frac{Z(p')}{Z(p)}
 =\exp\left(\frac{a_i-a_i'}q + O\left(\frac{D+h+1}{Q^2}\right)\right). \tag{2}
$$
All constants here and below are absolute unless specified. This extends the forbidden-colour calculation of Eriksson, Lemma 4.

For a set $T$ containing a chosen vertex $i$, let $C_T$ sum the products of $-b_e$ over connected spanning edge sets of $J[T]$, with $C_{\{i\}}=1$. Group the edge expansion by the component of $i$:
$$
 Z_J(p)=\sum_{T\ni i} C_T\left(q-h+\sum_{j=1}^h\prod_{v\in T}p_{vj}\right) Z_{J-T}(p). \tag{3}
$$
The empty partition function is 1. This is a polynomial identity from integer $q\ge h$. For $|T|=t$, $|C_T|$ is at most $2^{t-1}$ times the spanning tree count. Indeed sort edges once, and group connected sets by their greedy minimum spanning tree. For a fixed tree, optional edges are exactly those later than every edge on their tree path. Summing over them inserts factors $1-b_e$ of modulus at most 1. This is the tree estimate of [Penrose as used by Sokal, Proposition 4.1](https://arxiv.org/pdf/cond-mat/9904146#page=13). Over all such $T$ the tree count is at most $(4D)^{t-1}$ by rooting at $i$, ordering children deterministically, encoding the tree by its depth-first up/down walk and choosing each new neighbour in at most $D$ ways.

Induct on vertex count, with $|Z_J/Z_{J-i}|\ge Q/2$ for each choice of $i$. On division of (3) by $Z_{J-i}$ each smaller-graph ratio has modulus at most $(2/Q)^{t-1}$ by successive deletions. Write $s=16D/Q\le1/16$. The quotient equals $q-a_i$ up to error at most $(Q+2h)s/(1-s)$, proving the induction since $|a_i|\le2h$. When one entry changes, the denominator $Z_{J-i}$ stays fixed. The quotient changes by $a_i-a_i'$ up to at most $2s/(1-s)$, since only one product changes for each $T$. The original quotient is $q+O(D+h)$ and the change is bounded by $2+2s/(1-s)$. Divide the two quotients and expand the logarithm at 1 to obtain (2). None of these estimates depend on the number of low-degree vertices.

## 3. Only one pair can be responsible for an outer zero

Merge parallel edges by multiplying their equal-colour factors, then repeatedly delete vertices of degree zero or one to obtain the simple core $H$. This preserves the edge domain. Each discarded vertex contributes only $q$ or $q-b_e$, whose zeros have $R\le1$. Keep zero-weight edges in the graph. Corank never increases. Write $B=1$ in case 1 and $B=4$ in case 2. We analyze any sequence with $k\to\infty$ and a zero at least as far from 1 as the corresponding candidate. Thus $R\ge (B-o(1))k/L$ and $Q=R+O(1)$.

Set $D=\lfloor k/L^6\rfloor$. Let $X$ consist of core vertices of degree greater than $D$, $h=|X|$, $J=H-X$. Since $\sum_{v\in H}(\deg v-2)\le 2k$, we have $h=O(L^6)$ and at most $2k+2h$ edges from $X$ to $J$. Section 2 applies.

Partition $X$ into colour classes $\pi$, with $t=h-|\pi|$. Let $p_\pi$ be the product of $1-b_e$ on edges internal to these classes. At each vertex $i$ in $J$ set the named factor for class $C$ equal to $\prod_{u\in C\cap N(i)}(1-b_{iu})$, with unused names given factor 1. Write $Z_\pi$ for the resulting function on $J$, and $0$ for the discrete partition. With $(q)_j=q(q-1)\cdots(q-j+1)$, grouping colourings gives
$$
 \frac{Z_H(q)}{(q)_h Z_0}=1+\sum_{\pi\ne0} W_\pi,\qquad
 W_\pi=p_\pi\frac{(q)_{h-t}}{(q)_h}\frac{Z_\pi}{Z_0}. \tag{4}
$$
The denominator does not vanish in the range considered. For each block retain one existing name. At most twice the boundary-edge count in single-entry edits is required. Let $A_\pi$ be the sum over $i$ of the decrease of $a_i$ from partition 0. By (2),
$$
 Z_\pi/Z_0=\exp(A_\pi/q+O((k+h)(D+h+1)/Q^2))
            =\exp(A_\pi/q+O(L^{-4})).
$$
Merging two classes with current factors $p,t'$ at $i$ reduces its $a_i$ by $(1-p)(1-t')$, of modulus at most $B$. At most $\max(0,d_X(i)-1)$ such mergers at $i$ involve two classes both incident there. Their summed count is at most $k+h$: retain only cross edges with $e$ edges and $s$ touched low vertices. This graph has corank at most $k$, hence $e-s\le k+h$. Thus $|A_\pi|\le B(k+h)$. For a single pair $u,v$ in $X$ we have more precisely
$$
 A_{uv}=\sum_{i\in J\cap N(u)\cap N(v)} b_{iu} b_{iv},\qquad |A_{uv}|\le B a_{uv},
$$
where $a_{uv}$ counts these common low neighbours. For two distinct pairs $a_{uv}+a_{u'v'}\le k+h$: a vertex counted twice has at least three incident high vertices.

There are at most $h^{2t}$ partitions of rank $t$ by encoding each through $t$ pair identifications. The sum of the absolute values for $t\ge2$ is at most
$$
 \exp(B(k+h)/Q+O(L^{-4}))
 \sum_{t\ge2}\left(\frac{h^2}{Q-h}\right)^t
 \le k^{-1+o(1)}. \tag{5}
$$
A zero requires a pair term of modulus at least $1/(2h^2)$, so $h\ge2$ and
$$
 \Re(A_{uv}/q)\ge\log(Q-h)-2\log h-O(1)\ge L-O(\log L).
$$
It follows that $Q\sim Bk/L$, $a=a_{uv}\sim k$. Every other pair has $o(k)$ common low neighbours, so the sum of their moduli is $\le k^{-1+o(1)}$. Denote the sum of all nonconstant terms except this one pair by $U$. Then $|U|\le k^{-1+o(1)}$, with $U=0$ if $h=2$.

## 4. Compare on the scale of the missing neighbours

Write $d=k+1-a\ge0$, since $K_{2,a}$ has corank $a-1$. Nonempty $H$ has total excess at most $2k-2$. After the pair contributes at least $2a-4$, at most $2d$ remains. Thus at most $2d$ common low neighbours have degree greater than two. Also $\deg v-a\le 2d$. If $h>2$ then $2d\ge D-1$ because there is a third high vertex. These bounds include graphs with extra components.

For each common low neighbour put $x_i=b_{iu}$, $y_i=b_{iv}$. Let $C$ be those of degree two and $T$ the rest. The vertices in $C$ factor independently. Merging $v$ into $u$ affects at most $|T|+2d$ other low vertices, with at most two edits apiece. Its high-edge factor is $p=1-b_{uv}$ if adjacent and $p=1$ otherwise. It must be nonzero. The equation $W_{uv}/(1+U)=-1$ now gives
$$
 -1=\frac{p}{w}
 \prod_{i\in C}\left(1+\frac{x_i y_i}{q-x_i-y_i}\right)
 \exp\left(\sum_{i\in T}x_i y_i/w+E\right),
 \qquad |E|=o\left(\frac{d}{RL}\right). \tag{6}
$$
For $d=0$ the error is identically zero. To verify the scale for $d>0$, (2) and replacing $q$ by $w$ cost $O(d(D+h+1)/R^2)$. Replacing $q-h+1$ by $w$ and absorbing $1+U$ into the exponential cost $O((h-2)/R+|U|)$. These last errors vanish for $h=2$. Otherwise $d\ge(D-1)/2$, so both are $o(d/(RL))$ since $h=O(L^6)$ and $R\sim Bk/L$. This use of the deficit is needed even if the missing count is just one.

## 5. Real interval

Take $0\le\theta\le\pi$ by conjugation. For $x,y\in[0,1]$ and $|z|\le1/4$,
$$
 \log\left(1+\frac{xy}{q-x-y}\right)
 =\log(1+(1-x)(1-y)z)-\log(1+(1-x-y)z)
 =xy F(z)+O((1-xy)|z|^2).
$$
Indeed the first-order terms match. The remaining difference vanishes at $(1,1)$, and both its partial derivatives are $O(|z|^2)$ by the series, uniformly on the square. Use $(1-x)+(1-y)\le2(1-xy)$. For $T$, replace $1/w$ by $F(z)$ with error $O(d/R^2)$. Put $\delta=\sum_{i\in C\cup T}(1-x_i y_i)$ and $s=d+\delta$. Then (6) is
$$
 -1=pz\exp((N-s)F(z)+E'),\qquad
 0<p\le1,\quad 0\le N-s\le N,\qquad |E'|=o(s/(RL)).
$$
Again $E'=0$ if $s=0$. Suppose $s>0$. By Section 1, $r\le r_*$. For $\theta\ge\theta_*$, taking moduli gives
$$
 \log(1/r)\le(N-s)u_*+|E'|<Nu_*=\log(1/r_*).
$$
For $\theta\le\theta_*$ the absolute value of the phase before reduction modulo $2\pi$ is at most
$$
 \theta_*+(N-s)v_*+|E'|<\pi,
$$
because $v_*\sim\pi/N$ and $RL\sim k$. Both are impossible. Hence $d=\delta=0$. The subgraph $K_{2,k+1}$ then uses the entire corank. A graph of minimum degree two containing this connected subgraph cannot have extra edges or vertices at the same corank: any additional component has a cycle, and a forest attached to the subgraph at most once per tree would leave a leaf. Consequently the core is exactly this graph and all its edges have parameter 1.

## 6. Complex disk

Let $M(R)=\log(1+4/(R-3))$. For $R\ge S_k$ we have $\log R\ge kM(R)$. Each clean factor in (6) has modulus at most $\exp M(R)$, since $|xy|\le4$ and
$$
 |q-x-y|=|w+(1-x)+(1-y)-1|\ge R-3.
$$
Each summand for $T$ has real part at most $4/R=M(R)+O(R^{-2})$. Thus
$$
 kM(R)\le\log R\le(k+1-d)M(R)+O(d/R^2)+|E|.
$$
Since $M(R)\sim4/R$, this excludes all $d\ge2$ for large $k$, uniformly even for growing $d$.

If $u,v$ are adjacent, their common neighbours and this edge already cost corank $a$. Hence $d=1$, $a=k$, and the core is exactly the graph claimed, by the same minimum-degree argument. Now $h=2$, $U=0$, $T$ is empty and (6) has no error (the two terminals are the only high vertices). Equality is necessary in every modulus estimate. Therefore $R=S_k$ and $|x_i y_i|=4$ everywhere. In the disk the only parameter with modulus 2 is 2 itself. Equality in $|w-3|\ge R-3$ requires positive real $w$. The clean factors are then positive and (6) forces $p=-1$, as desired.

It remains to exclude a nonadjacent pair when $d=0$ or $1$. Here $p=1$, $h=2$. Set $\phi=\arg w\in(-\pi,\pi]$, $t_i=x_i y_i e^{-i\phi}$. Expanding the clean logarithms at infinity in (6) gives
$$
 -1= w^{-1}\exp\left(R^{-1}\sum_{i\in C\cup T}t_i+O(k/R^2)+E\right).
$$
Taking absolute values and using $\log R\ge kM(R)$,
$$
 0\le\sum_i(4-\Re t_i)
 \le 4(k+1)-R k M(R)+O(k/R)+R|E|=O(L).
$$
As $|t_i|\le4$, $(\Im t_i)^2\le8(4-\Re t_i)$. The absolute imaginary contribution to the exponent is at most $O(\sqrt{kL}/R)+O(k/R^2)+|E|=o(1)$. Some term has $4-\Re t_i=O(L/k)$, so along the sequence its product has modulus tending to 4. Compactness and the unique farthest point 2 of the parameter disk force both parameters for this term to tend to 2. Thus $e^{-i\phi}\to1$, and $\phi\to0$. The total phase tends to zero, which cannot give $-1$. This is where the extra edge becomes essential in the disk domain.

All exclusions were proved for arbitrary sequences of potential competitors as $k\to\infty$. If either conclusion failed for arbitrarily large integers, choosing such a sequence of failures would contradict the corresponding exclusion. The examples in Section 1 attain both bounds. The proof gives no explicit first value of $k$.
