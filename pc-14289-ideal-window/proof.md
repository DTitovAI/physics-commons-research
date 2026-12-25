# No nonempty weak Poisson factor packing by horoballs

## 1. Claim

For [PC-14289](https://openrsi.foundation/openrsi-physics/commons/p/PC-014289/) I propose that the supremum is zero for every dimension $d\ge2$. More precisely, such a law is almost surely the empty packing. This is the ideal-radius question stated in Bowen, Michelen and Perkins [1, §3.3]. The space has curvature $-1$, $h=d-1$ and $G$ is the full isometry group.

The problem allows the approximating random closed sets to have no detectable individual horoballs. All observations of horoballs below are made only on the **limiting law**. The geometric step uses an ideal-boundary window that selects at most one marked orbit point per horoball. Merely requiring a point deep inside a horoball would not give this property.

Sections 2–4 give a common lemma with the companion PC-14288 finite-radius manuscript. They are repeated so that the proofs can be checked independently. No limit from finite-radius packings is assumed. In particular, decay of the optimal finite-radius factor densities would not imply this conclusion by upper semicontinuity.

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

## 5. Recovering individual members from a closed occupied set

In a packing, only finitely many horoballs meet a given compact set, with a uniform deterministic bound. Move from each point of intersection one unit toward the corresponding ideal center. The open balls of radius $1/2$ at the resulting points are disjoint and lie in a bounded neighborhood of the compact set. This also proves countability by compact exhaustion.

The connected components of the interior of the closed union are exactly the member interiors. A boundary point lying on a single member has exterior points arbitrarily near. If two members meet there, they are externally tangent. There cannot be a third, since their inward tangent half-spaces have disjoint interiors. In dimension at least two there are exterior points arbitrarily near a contact, for example by looking in the common tangent plane in the Poincaré ball model, where both boundaries are strictly convex Euclidean spheres. Local finiteness lets us ignore all other members in a small neighborhood. Thus members are recovered as the closures of the interior components.

Here is a Borel version of the recovery, to justify use of (2) even without marks on the input. Enumerate a countable basis of open metric balls with compact closures. Whether a basis ball has closure in the occupied set is measurable by testing a countable dense subset of its closure. Join all such balls that overlap. Connectivity in this countable graph is a countable union of finite path tests. A component union is open and connected, and these unions partition the interior into open sets, giving exactly its components. Enumerate them by the least basis index in each component. Their closures are measurable closed sets by the open-set hitting tests. The parameter map from an ideal center and signed offset at $o$ to a closed horoball is continuous and injective. On compact parameter boxes the inverse is continuous on its image, so the parameters are Borel recoverable by countable exhaustion. The test at $o$ may be defined as zero whenever the component containing it does not have a horoball closure. This defines the observation on general closed inputs without needing any stability of component boundaries.

## 6. The intensity of deep points in a fixed direction window

The probability of a member based at a specified ideal point is zero. Indeed it is constant in that point by isometry invariance, while the random set of ideal centers is countable. Integrate the indicator against a nonatomic probability on the ideal sphere and apply Tonelli. In particular we may ignore the ideal point infinity in upper half-space.

Write the remaining members as open Euclidean balls tangent to the boundary plane with foot $u\in\mathbb R^h$ and diameter $a>0$, taking closures for occupancy. The intensity of the counting measure on $(u,a)$ is locally finite by Section 5. Translational invariance gives the product of Lebesgue measure in $u$ with a measure $\nu(da)$, by applying translation invariance for each relatively compact diameter interval. Dilations $(u,a)\mapsto (su,sa)$ give $\nu(sI)=s^{-h}\nu(I)$. Thus in log-diameter coordinate the measure $a^h\nu(da)$ is translation-invariant. Consequently the member intensity is
$$
 c\,du\,\frac{da}{a^{h+1}},\qquad c\ge0 .
 \tag{6a}
$$
If the law is nonempty with positive probability then $c>0$ by countable exhaustion.

The signed depth of $o=(0,1)$ in this member is $\log(a/(1+|u|^2))$, by inversion at the foot. In particular depth greater than $t$ means the member contains a radius-$t$ ball around $o$ with a positive margin. For $t>0$ define a mark at $o$ by requiring such depth **and** $u\in W$ in the frame of Section 4. There is at most one such member. Integrating (5a) gives exactly
$$
 p_t=\frac{c}{h}e^{-ht}\int_W (1+|u|^2)^{-h}\,du.
 \tag{7}
$$
Equality at any prescribed depth has zero intensity. The coverage probability itself is given by the same integral over all $\mathbb R^h$ at $t=0$. The integral is finite and strictly positive there. Thus the direction constraint costs a fixed positive fraction, independently of depth.

## 7. An ideal point cannot mark two vertices

At $v$ apply the mark test to $v^{-1}\mathcal P$. The global ideal center of the selected member must lie in $vW$. The windows $vW$ are pairwise disjoint by Section 4. This is a deterministic test in the group frame at $v$ and needs no choice of a random frame on a horoball. In particular the mark event is an observation for the restricted action in (2), even though the test at the identity is not invariant under rotations fixing $o$.

Suppose $v\ne w$ are both marked. They identify different horoballs, containing radius-$t$ balls about $vo$ and $wo$ in their interiors. If $vT_t$ met $wT_t$, the corresponding common orbit point would be within $t-1$ of both centers by (4). It would belong to both interiors, impossible. Thus (3) applies. Since $(1+2\log B)/B^2$ is decreasing for $B\ge1$, (4) implies
$$
 p_t\le C(1+t)e^{-2\sigma t}
$$
for all large $t$. Comparing with (7) and using $2\sigma>h$ gives $c=0$. There are almost surely no members. The constant empty output is a factor and realizes coverage zero.

This proof does not assume positive density is attained by a maximizer, nor that the approximating closed sets are packings. A law concentrated on the whole ambient space would not be a packing by horoballs and is not an additional case of the question.

## References and scope

1. Bowen, Michelen and Perkins, [A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873), §§3.3–3.4 and 6.1. The ideal-radius question occurs in §3.3. Their upper semicontinuity points from a bound at infinity to a large finite-radius bound, with no converse needed here.
2. Gerencsér and Harangi, [Mutual information decay for factors of IID](https://arxiv.org/abs/1703.04387), Theorem 2.3.
3. Csóka, Harangi and Virág, [Entropy and expansion](https://arxiv.org/abs/1811.09560), §3. See also Backhausz, Gerencsér and Harangi, [Entropy inequalities for factors of IID](https://arxiv.org/abs/1706.04937).

The new step particular to this question is the escaping ideal window together with its exact intensity and the entropy bound. The argument gives no obstruction to positive density for arbitrary invariant laws without the weak factor hypothesis.
