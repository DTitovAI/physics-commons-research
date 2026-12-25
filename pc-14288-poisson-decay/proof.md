# Large hyperbolic balls in weak Poisson factors

## 1. Claim

This is a proposed solution to [PC-14288](https://openrsi.foundation/openrsi-physics/commons/p/PC-014288/), Question 60 of Bowen, Michelen and Perkins [1]. Fix $d\ge2$ and put $h=d-1$. Write $D_d(r)$ for the supremum of coverage probabilities in the question, with curvature $-1$, hyperbolic radius $r$ and full isometry group $G$. For constants depending only on the fixed dimension, I obtain, for all sufficiently large real $r$,
$$
 c_d r e^{-hr}\ \le\ D_d(r)\ \le\ C_d (1+r)e^{-\eta_d r},\qquad \eta_d>0.
 \tag{1}
$$
In the plane one can take $\eta_2=1$. Thus $D_2(r)$ has order $r e^{-r}$. The upper bound alone answers the question. It applies even if the approximating equivariant laws on closed sets are not required to be packings. In the lower bound we use factors which actually produce packings before taking weak limits.

Sections 2–4 are a common argument with the companion manuscript for PC-14289. They are included in both for independent verification. The observation in Section 5 is specific to finite balls. The sharper planar count and the Gibbs lower bound are additional arguments for the finite-radius problem.

## 2. Entropy on a discrete free orbit

Let $\Gamma<G$ be a discrete free group of finite rank $k\ge2$ with free basis $s_1,\ldots,s_k$. Use edges from $v$ to $vs_j$, counting each undirected edge once. For any finite Borel observation $L$ of the random closed set $\mathcal P$ put $X_v=L(v^{-1}\mathcal P)$. For a weak Poisson factor we have
$$
 \sum_{j=1}^k I(X_1;X_{s_j})\le H(X_1).
 \tag{2}
$$
Here $1$ denotes the identity, $H$ denotes Shannon entropy with natural logs and $I$ denotes mutual information. This is the free-group edge–vertex inequality, see Gerencsér and Harangi [2, Theorem 2.3]. We include details of the hypotheses and a proof following the random order method of Csóka, Harangi and Virág [3].

First take a factor of the Haar Poisson process. Restriction to $\Gamma$ gives a factor of independent identically distributed labels. Indeed a Borel fundamental domain for the left action partitions $G$ by its translates. Pull the restrictions of the process back to this domain. They are independent by disjointness and identically distributed by left invariance, even when the domain has infinite measure. This is the construction in [1, Lemma 53]. A domain can also be chosen by taking a countable cover of $G$ by open sets each disjoint from its own nontrivial translates and keeping only the points whose orbits missed all earlier sets.

Suppose first that the observation depends on finitely many independent inputs. Give the input sites independent continuous priorities. For fixed priorities let $a(v,u)$ be the reduction in conditional entropy of $X_v$ upon revealing the label at $u$ after those with smaller priorities. Take the average over priorities. Only the finite support of the observation matters, since extra inputs are independent. Thus $a(v,u)\ge0$, $\sum_u a(v,u)=H(X_v)$ and $a$ is left-translation invariant. Here and below sums over input sites can be evaluated on the finite support first. For a pair of observations use the same priorities on the union of their input sets. The chain rule for conditional mutual information gives an averaged reduction for the pair at least $\max(a(v,u),a(w,u))$. Subtraction yields
$$
 I(X_v;X_w)\le\sum_u\min(a(v,u),a(w,u)).
$$
Summing over the $k$ edges at $1$ in (2) and translating by $u^{-1}$ turns the right side into the sum of $\min(a(x,1),a(y,1))$ over the undirected edges of the Cayley tree. Root that tree at $1$. Each term is bounded by the weight of the child. The sum is at most $\sum_x a(x,1)=H(X_1)$. Finite-input observations approximate measurable finite-valued observations in probability by cylinder approximation, so finite-alphabet entropy continuity proves (2) for every factor.

Finally, the local space of closed sets is metrizable and Polish with continuous isometry action. Approximate the finite partition defining $L$ in measure **under the limiting law** by a partition into continuity sets for that law. For example, choose disjoint compact subsets inside the atoms missing arbitrarily little probability, thicken them disjointly using radii whose level sets have measure zero, and assign the remainder to one atom. For this partition the one- and two-site probabilities converge under weak convergence by invariance and continuity of the action. Apply (2), take that limit, then remove the partition approximation. This step avoids applying discontinuous geometric tests directly to weakly converging samples.

## 3. Disjoint translates of a finite tree

A mark is a binary observation $Y_v$ of the above kind with marginal $p$. Suppose that almost surely the left translates $vT$ for marked $v$ are pairwise disjoint, where $T$ is a finite connected set of $B$ vertices containing $1$ in the Cayley tree. Let $m_j$ count edges $w\to ws_j$ inside $T$, and suppose $m_j\le B/2$ for every $j$. Then
$$
 p\ \le\ 4(1+2\log B)/B^2 .
 \tag{3}
$$

Label a site $x$ by $w\in T$ if $x=vw$ for a marked $v$, and by a blank otherwise. This is a finite observation, and any ties on a null set may be sent to blank. Each nonblank value has probability $p$ by invariance. The blank has probability $1-Bp$. Across an edge $x\to xs_j$ the two labels share a common variable. Its value is $w$ when $x$ has label $w$ and $ws_j\in T$, and blank otherwise. From the other endpoint recover it by testing whether its label $w'$ has $w's_j^{-1}\in T$. In that case the same translate already covers $x$ and forces its label. Thus the common variable has $m_j$ nonblank values of mass $p$ each. Its entropy is a lower bound on the mutual information.

For $0\le x\le1$ define $D(x)=x+(1-x)\log(1-x)=\sum_{\ell\ge2}x^\ell/(\ell(\ell-1))$, including the endpoint by continuity. For $p>0$ the entropy with $m$ nonblank values is $mp(1+\log(1/p))-D(mp)$. Since $\sum m_j=B-1$, (2) gives
$$
 D(Bp)-\sum_j D(m_j p)\le p(1+\log(1/p)).
$$
The power series gives $D(m_jp)\le(m_j/B)^2D(Bp)$ and $\sum_j(m_j/B)^2\le1/2$. Therefore $B^2p^2/4\le p(1+\log(1/p))$. If $p\ge B^{-2}$ use $\log(1/p)\le 2\log B$. Smaller $p$, including zero, already satisfies (3).

## 4. An orbit with many vertices per unit of displacement

We construct, once per dimension, a discrete free group and for each sufficiently large $t$ a finite prefix tree $T_t$ as in Section 3 such that
$$
 d(o,wo)\le t-1\quad(w\in T_t),\qquad |T_t|\ge c\exp(\sigma t),\qquad 2\sigma>h.
 \tag{4}
$$
The orbit of $o$ has separation greater than one. There is also a bounded open set $W$ of ideal points of positive Euclidean measure with $gW\cap W=\varnothing$ for all $1\ne g\in\Gamma$.

Use upper half-space $(x,z)$ with $x\in\mathbb R^h$, $z>0$, $o=(0,1)$. Fix $C=16\sqrt h$ and an integer $J$ with $J!>C^{hJ}$, possible since $(J!)^{1/J}$ is unbounded. Put $N=2^{J+2}$. For $p\in\{1,\ldots,N\}^h$ put $a_p=6p$, $b_p=a_p+3e_1$. Take the isometries
$$
 s_p(x,z)=(a_p,0)+\frac{(x-b_p,z)}{|x-b_p|^2+z^2}.
 \tag{5}
$$
The two families of closed unit half-balls at the $a_p$ and $b_p$ are mutually disjoint. Each map takes the exterior of the half-ball at $b_p$ into the half-ball at $a_p$, and its inverse interchanges the roles. Hence any nonempty reduced word carries $o$ into the half-ball designated by its first letter. This proves freeness and discreteness, and separation greater than one since every such image has horizontal distance at least five from zero and height at most one. The same argument at infinity applies to $W=\{x:|x|<1\}$, giving the asserted disjointness.

Only positive words are needed for (4). Allow all choices for the first index. For a transition from $p$ to $q$ of scale $j\in\{1,\ldots,J\}$, in each coordinate choose an integer offset in $[2^j,2^{j+1}-1]$, with sign toward the more distant end of $[1,N]$ (break ties deterministically). Every choice fits since the available margin is at least $2^{J+1}$. There are exactly $2^{jh}$ choices, the scale is recoverable from the transition and different choices give different letters.

For a word $w=s_{p_0}\cdots s_{p_l}$ write $j_i$ for its transition scales. Applying the word from right to left, each nonempty suffix sends $o$ into the unit half-ball at its leading $a_q$. For the next letter $s_p$ the Euclidean distance of that point from $(b_p,0)$ is at most
$$
 1+3+6\sqrt h\,2^{j+1}\le C\,2^j.
$$
Thus the denominator in (5) is at most $(C\,2^j)^2$. The rightmost letter starts with denominator bounded by $M_0=\max_p(1+|b_p|^2)$. The final horizontal norm is bounded by $M_1=1+\max_p|a_p|$ and the height is at most one. Using $2\cosh d(o,(x,z))=(1+|x|^2+z^2)/z$, we obtain
$$
 d(o,wo)\le L_0+\sum_{i=1}^l 2\log(C\,2^{j_i}),\qquad
 L_0=\log\big((2+M_1^2)M_0\big).
 \tag{6}
$$

In each block of $J$ consecutive transitions take every scale once in **any order**. The cost per block and the number of distinct continuations per starting letter are
$$
 L=2J\log C+J(J+1)\log2,\qquad
 A=J!\,2^{hJ(J+1)/2}.
$$
Thus $\sigma=(\log A)/L>h/2$. The factorial is essential for this bound. At $t\ge1+L_0$ take $n=\lfloor(t-1-L_0)/L\rfloor$ complete blocks and all prefixes, including the empty word. There are $N^h A^n$ full words. Equation (6) bounds every prefix since all costs are positive. Every nonleaf has at least two children, even at the last transition of a block. For each color there is at most one outgoing edge per parent and all edges in this prefix set go to positive-word children, so $m_j\le(B-1)/2$. This proves (4), with constants independent of $t$.

## 5. An upper bound for finite balls

Let $\delta$ be coverage for any law in the question and let $V_s$ denote the volume of the radius-$s$ ball. The center process is locally finite by separation. It is recoverable from the closed union since the components of the interior are the open balls. At a contact point of two balls the common tangent directions leave the union, and local finiteness excludes any accumulation of other members there. There cannot be a third ball at the same point since the interior tangent half-spaces must be disjoint. This is why we use $d\ge2$.

For clarity on measurability, for $0<\rho<r$ a center within closed distance $\rho$ of $x$ is equivalent to the entire closed ball of radius $r-\rho$ about $x$ belonging to the occupied set. Its open interior is connected, and containment in a member gives the distance bound by extending a geodesic. This test is Borel by using countably many dense points. These neighborhood tests recover the center set measurably. Its intensity measure is a constant $\lambda$ times volume by isometry invariance and local finiteness with a deterministic bound on compact sets. Therefore $\delta=\lambda V_r$ (boundary centers have probability zero).

Mark $v\in\Gamma$ when there is a center within $\rho=1/4$ of $vo$. The probability is
$$
 p=\lambda V_\rho=\delta V_\rho/V_r.
$$
Two distinct marked vertices name distinct centers by orbit separation. If their translates of $T_r$ intersect, a common orbit point puts the marked vertices at distance at most $2(r-1)$. The two centers would then be at distance at most $2(r-1)+2\rho<2r$, impossible. Equation (3) with (4) gives
$$
 \delta\le C_d (1+r)e^{(h-2\sigma)r}.
 \tag{7}
$$
Indeed $V_r$ is comparable to $e^{hr}$ at large $r$ by integrating $\sinh^h s$ in polar coordinates, and $(1+2\log B)/B^2$ decreases for $B\ge1$. This is uniform in the law. The rest of the proof sharpens and complements (7).

## 6. Sharp exponential rate and polynomial factor in the plane

In the upper half-plane, take $o=i$ and the real fractional linear maps
$$
 A(z)=z+2,\qquad B(z)=z/(2z+1).
$$
In this section write $b$ for the number of tree vertices. The four regions where a point is closer to $so$ than to $o$, for $s=A,A^{-1},B,B^{-1}$, are respectively the half-planes $\Re z>1,\ \Re z<-1$ and the open half-disks of radius $1/2$ centered at $1/2,-1/2$. The latter follow by conjugating with $z\mapsto-1/z$, which fixes $i$ and interchanges $A$ and $B^{-1}$. They have disjoint interiors. Each letter maps the strict exterior of the region for its inverse to its own region. Thus any nonempty reduced word sends $i$ into the first letter's region. The group is free, and deleting the first letter strictly decreases displacement, since for $w=su$ the inequality $d(wo,so)<d(wo,o)$ says exactly $d(uo,o)<d(wo,o)$. Taking inverses proves the prefix property as well.

Use all words of displacement at most $r-1$. This is a finite subtree by
$$
 2\cosh d(i,gi)=a^2+b_0^2+c^2+d_0^2,\qquad
 g=\begin{pmatrix}a&b_0\\c&d_0\end{pmatrix}\in{\rm SL}_2(\mathbb Z).
$$
The formula follows directly from the upper half-plane distance. The matrices are identity modulo two, so a nonidentity projective element has squared norm at least six (if both off-diagonal entries vanish it is the projective identity). This gives orbit separation greater than one, as well as discreteness. The above conjugation balances the two **undirected** edge counts, so both equal $(b-1)/2$.

Conversely every determinant-one integral matrix congruent to the identity modulo two is generated projectively by these two maps. Reduce its first column by left multiplication, subtracting an even multiple of the smaller nonzero coordinate from the larger to bring its magnitude at most to that of the smaller. Equality is impossible by opposite parities. Since the first coordinate stays odd, the algorithm ends at $(\pm1,0)$ and only a projective power of $A$ remains.

For large integers $M$ there are at least $c_0 M^2$ coprime pairs $1\le a,c\le M$ with $a$ odd and $c$ even. Indeed from $M^2/4+O(M)$ candidates, the count with an odd common divisor above one is at most
$$
 \sum_{\substack{3\le j\le M\\j\ {\rm odd}}}
 \left(\frac M{2j}+1\right)\frac M{2j}
 \le \frac{M^2}{4}\sum_{j\ge3}j^{-2}+O(M\log M),
$$
with series less than one. Choose $1\le d_0\le2c$ inverse to $a$ modulo $2c$ and $b_0=(ad_0-1)/c$. Then $d_0$ is odd, $b_0$ is even and $0\le b_0\le2a$. These matrices give distinct projective elements and squared norm at most $10M^2$. With $M=\lfloor e^{(r-1)/2}/\sqrt{10}\rfloor$ each belongs to the tree, so $b\ge c_1 e^r$ at large $r$. Applying Section 5 with this tree proves $D_2(r)\le C(1+r)e^{-r}$.

## 7. A matching lower order in the plane and a lower bound in every dimension

This section uses the Gibbs existence result of [1, Theorem 32], not needed for the upper bounds. Its Assumption 31 holds here. The isometry group is locally compact and second countable with compact point stabilizer. The metric is proper and volume gives spheres zero mass. Compact hyperbolic manifolds exist in each dimension (in dimension two take a closed hyperbolic surface, and see [6] for higher dimensions). Their lattices have a sequence of finite covers converging locally to hyperbolic space by [1, Fact 14].

We check the source of randomness in using that result. The finite-time factors of [1, Definition 5 and Lemma 36] can be obtained from the stipulated Haar process. Here is an explicit argument. Project the Poisson frames $g$ to $go$. The projection is Poisson of constant positive intensity and the conditional frames at these distinct points are independent uniform frames by Haar disintegration over the compact stabilizer. At each point choose a reference frame by orthonormalizing the tangent directions to its nearest $d$ other points in distance order. Almost surely there are no ties or degeneracies, by absolute continuity on bounded sets and countable exhaustion. In this frame the input frame gives independent Haar orthogonal marks conditional on the projected process. The first coordinate of a uniform unit vector has a continuous distribution, hence the distribution function transforms it into a uniform random variable. Its binary digits give an independent stream at each point.

Partition space by the projected Voronoi cells. Within each cell simulate space-time Poisson input of intensity volume times Lebesgue measure on any prescribed finite time interval, using its independent stream. Extra independent marks, such as exponential lifetimes, can be sampled from the same stream by splitting the digits into disjoint subsequences. For instance split the cell into bounded shells of integer radii around the nucleus, sample Poisson counts from their volumes times the time interval, then sample uniform points by rejection in bounding balls using the reference frame and polar volume coordinates. Zero-volume pieces receive no points. Conditional on the projection the union has precisely the prescribed space-time Poisson law. The construction is equivariant also for orientation-reversing isometries. Exceptional invariant inputs can be sent to the empty configuration. This argument avoids needing to change the given intensity of the source. Passing from separated center measures to closed unions at fixed radius is continuous locally. Thus [1] supplies an invariant weak Poisson factor Gibbs law for each activity used below, with the required source.

Write $R=2r$, $U=B_R(o)$, $V=V_R$ and choose physical activity $\lambda=z/V$. In the remainder of this section let $\rho$ be the resulting center intensity per unit volume and put $m=\rho V$. Condition on the exterior of $U$, let $T\subset U$ be the region still available to centers, and set $H=\lambda\,\mathrm{vol}(T)$. We use the free-volume comparison of Jenssen, Joos and Perkins [5] in this geometry. The conditional empty probability is the reciprocal of the partition function on $T$, hence at least $e^{-H}$. Also $\rho=\lambda\Pr(U\text{ empty})$ by the insertion identity. To see it, single out one point in the conditional partition integral in any bounded region. The remaining configuration must allow its insertion. Average over the exterior and use invariance. Jensen's inequality now gives
$$
 m\ge z\exp(-\mathbb E H).
$$
Conditional on the exterior, the intensity at $x\in T$ is $\lambda$ times the probability of no center in $T\cap B_R(x)$. It lies between $\lambda(1-\lambda\,\mathrm{vol}(T\cap B_R(x)))$ and $\lambda$, by the upper intensity bound and the union bound. Integrating and averaging gives
$$
 m\ge\mathbb E H-z^2\,V^{-2}\int_U\mathrm{vol}(U\cap B_R(x))\,dx.
$$
For $s=d(o,x)\le R$ the lens is inside a ball at the midpoint of radius $R-s/2+\log4$. Indeed the hyperbolic cosine of the distance to the midpoint is the sum of the hyperbolic cosines of the distances to $o,x$ divided by $2\cosh(s/2)$, as seen in the hyperboloid model. Thus the integral divided by $V^2$ is at most
$$
 C_d V^{-2}\int_0^R e^{hs}e^{h(R-s/2)}\,ds\le C'_d e^{-hR/2}.
$$
Choose $z=e^{hR/4}$. Then $\mathbb E H\le m+C'_d$, so $m+\log m\ge hR/4-C'_d$ and $m\ge hR/8$ for large $R$. The coverage $m V_r/V_{2r}$ gives the claimed lower bound. This completes (1).

## References and scope

1. Bowen, Michelen and Perkins, [A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873), particularly §§1.4, 5, 6.1 and 8.1.
2. Gerencsér and Harangi, [Mutual information decay for factors of IID](https://arxiv.org/abs/1703.04387), Theorem 2.3, for (2).
3. Csóka, Harangi and Virág, [Entropy and expansion](https://arxiv.org/abs/1811.09560), §3, for entropy comparison by random revelation. See also Backhausz, Gerencsér and Harangi, [Entropy inequalities for factors of IID](https://arxiv.org/abs/1706.04937).
4. Wilkens, [Isomorphisms of Poisson systems over locally compact groups](https://arxiv.org/abs/2112.10267), Theorem 1.1, for the broader intensity question. The direct frame construction above suffices here.
5. Jenssen, Joos and Perkins, [On the hard sphere model and sphere packings in high dimensions](https://arxiv.org/abs/1707.00476), §3, for conditioning on the exterior of a neighborhood.
6. Belolipetsky and Lubotzky, [Finite Groups and Hyperbolic Manifolds](https://arxiv.org/abs/math/0406607), existence in dimensions above two.
7. Gil Fernández, Kim, Liu and Pikhurko, [New Lower Bound on Ball Packing Density in High-Dimensional Hyperbolic Spaces](https://wrap.warwick.ac.uk/id/eprint/188834/7/rnae282.pdf), introduction, for comparison with the unrestricted high-dimensional problem.

Neither an upper bound on all invariant packing densities nor an exact leading constant for the planar case is claimed.
