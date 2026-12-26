# Endpoint counting at a switching threshold

**PC-1529. Yes.** In every joint periodic subsequential limit in the question, the critical droplet at the vertex $0$ is almost surely finite. In fact the number of edges in the entire finite-torus disagreement is tight, uniformly in the side length. We use only an i.i.d. law with continuous strictly positive density $p$ on $(a,\infty)$, possibly $a=-\infty$, supported on its closure. No moment or shift-integrability bound is needed.

[Krishnan and Ray, §7, Question 7.1](https://arxiv.org/abs/2406.13089) ([journal article](https://doi.org/10.1093/imrn/rnaf169)) ask about flipping the status at the origin. Their Theorem 1.3 concerns a different perturbation, as does [PC-1530, #7867](https://github.com/OpenRSI-Foundation/physics-commons/issues/7867). We use the elementary alternating-component comparison also used in [PC-1528, #7860](https://github.com/OpenRSI-Foundation/physics-commons/issues/7860). The new step here is to count a threshold tie from both a monomer and a dimer coordinate, then move a possibly inaccessible threshold into the support. The argument is self-contained.

## 1. Two optimizers at a tie

Work on a side-$n$ torus with $n\ge3$, $V=n^d$ vertices, $dV$ edges and degree $D=2d$. A configuration has one selected item covering each vertex. Items are vertices (monomers) and edges (dimers). Write $J_u$ for the cost of item $u$ and define
$$
 A_u^i=\min_{m:\,m_u=i}\sum_{v\ne u} J_v m_v,\qquad
 K_u=A_u^0-A_u^1,\qquad
 P_u=m_u^0\mathbin{\triangle}m_u^1 ,
$$
where $m_u^i$ denotes the entire optimizing configuration with the indicator of item $u$ fixed to $i$. Both choices are feasible. These three objects are independent of $J_u$. All constrained optimizers are unique almost surely by conditioning on a differing cost. At the fictitious value $J_u=K_u$ exactly the two configurations tie, even if $K_u$ lies outside the support.

The differing dimer edges form a union of alternating simple paths and even cycles. Monomer status differs precisely at path endpoints. Every component avoiding the prescribed item could be exchanged in either optimizer, with its endpoint monomers when present. A nonzero cost difference would improve one optimizer and a zero difference would violate uniqueness. Thus only one component occurs. For a vertex $x$ it is a path starting at $x$. For an edge $e$ it can also be a cycle. In particular
$$
 \#\{x\text{ a vertex}:x\in P_e\}\le 2.                       \tag{1}
$$
Membership of a vertex in $P_e$ here always means a changed **monomer**, not just incidence to a changed dimer.

## 2. Two ways to integrate the same tie

For compact intervals $I,B$ inside $(a,\infty)$ and any vertex $x$ and edge $e$,
$$
\begin{aligned}
 &\mathbb E\left[p(K_x){\bf1}_{K_x\in I}
       {\bf1}_{J_e\in B}{\bf1}_{e\in P_x}\right]\\
 &=\mathbb E\left[p(K_e){\bf1}_{K_e\in B}
       {\bf1}_{J_x\in I}{\bf1}_{x\in P_e}\right].
                                                               \tag{2}
\end{aligned}
$$
Use zero for a restricted density off its interval.

To verify (2), fix all costs except $s=J_x,t=J_e$. For each pair of indicators $(i,j)$ minimize the remaining cost within that class, obtaining a number $c_{ij}$ or $+\infty$ for an empty class. Almost surely each nonempty class has a unique minimizer. The objective is the lower envelope of the at most four planes
$$
 c_{ij}+is+jt .
$$
A tie changing both indicators is a segment, ray or line of slope $1$ or $-1$, restricted to where the two planes are lowest. Triple ties are isolated since any three distinct square corners are affinely independent. Apart from these null endpoints, a vertical slice at fixed $t$ meets at most one tie changing $i$, at $s=K_x(t)$. A horizontal slice at fixed $s$ likewise meets at most one changing $j$, at $t=K_e(s)$. Thus the left side, conditionally, integrates $p(s)p(t)$ over the indicated pieces inside $I\times B$ using $|dt|$, and the right side uses $|ds|$. These agree exactly. This argument also covers adjacent $x,e$ where one class is impossible.

Let $G_x$ count edges in $P_x$ whose cost is in $B$. Sum (2) over all $x,e$, use (1) on the right, and use vertex transitivity on the left. With $m_I=\min_I p>0$ and $M_B=\max_B p<\infty$ this gives
$$
  \mathbb E[G_0{\bf1}_{K_0\in I}]
       \le \frac{2d M_B}{m_I}.                                \tag{3}
$$
It matters that we sum first over monomer endpoints. An edge-rooted disagreement may have arbitrarily many internal edges.

## 3. From typical edges to the whole path

Write $L$ for the number of differing dimers in $P_0$. Choose $B$ so that $q=\Pr(J_e\notin B)$ satisfies $\rho=2D\sqrt q<1$. For any $k\ge1$ there are at most $D^k$ simple $k$-edge paths starting at $0$. On any fixed one, the probability that at least half its edges are outside $B$ is at most $2^k q^{k/2}$ by independence. If $L\ge k$, the first $k$ edges are such a simple path. Hence (3) and Markov's inequality give
$$
 \Pr(L\ge k,\ K_0\in I)
   \le \rho^k + \frac{4dM_B}{k\,m_I}.                          \tag{4}
$$
No independence of the optimizing path from its costs was assumed.

## 4. Moving an inaccessible vertex threshold

The event $K_0\le a$ can be missed entirely by the density in (2). To handle it, let $H$ be the event that all costs of vertices within distance two of $0$ and edges incident to $0$ or one of its neighbors lie in a compact interval $C\subset(a,\infty)$. At most $1+D+D^2+D(1+D)$ items are involved. Thus for arbitrary $\epsilon>0$ one can choose $C$ so that $\Pr(H^c)\le\epsilon$ uniformly in $n$. Take $R\ge1$ with $C\subset[-R,R]$ and $R>a$.

On $H$,
$$
                   -2R\le K_0\le 3R.                          \tag{5}
$$
Indeed, remove the selected dimer $0y$ from the dimer-constrained optimizer and make $0,y$ monomers. Ignoring the origin cost, this gives $K_0\ge J_{0y}-J_y$. Conversely take the monomer-constrained optimizer and insert $0y$ for a prescribed neighbor $y$. If $y$ was a monomer the cost change ignoring the origin is $J_{0y}-J_y$. If $y$ was paired to $z$, replace $yz$ by $0y$ and a monomer at $z$, costing $J_{0y}+J_z-J_{yz}$. These upper bounds prove (5).

Translate all $D$ edge costs incident to $0$ by $h=3R$ upwards. Every configuration with a dimer at $0$ gains exactly $h$ in cost and every configuration with a monomer there is unchanged. Consequently $P_0$ and $L$ are preserved and $K_0$ is increased by $h$. On the translated image of $H$ the new threshold belongs to $I=[R,6R]\subset(a,\infty)$. In this change of variables the original product density divided by the new one is at most
$$
 \Lambda=\left(\max_{u\in C}\frac{p(u)}{p(u+h)}\right)^D<\infty .
$$
We restrict the original integral to $H$ before comparing densities. Applying (4) to the translated event and enlarging it gives
$$
 \sup_{n\ge3}\Pr_n(L\ge k)
 \le\epsilon+\Lambda\left(\rho^k+\frac{4d M_B}{k\,m_I}\right).   \tag{6}
$$
Only $L$ must be preserved. The set of edges with costs in $B$ can change. First take $k\to\infty$ with $C,R$ fixed and then $\epsilon\downarrow0$. This proves tightness.

## 5. Every joint periodic limit

For each finite torus the unrestricted optimizer is the constrained optimizer of its own origin status. This equality passes to the joint limit coordinate by coordinate: the status and the comparison at any fixed item are cylinder events. Intersect over the countable item set. The requested disagreement therefore equals $M^0\triangle M^1$ almost surely.

In any fixed finite box, the count of differing items in the periodically extended pair is at most $L+2$ once the torus is large enough that the box embeds without repetitions. The event of at least $k+2$ differing items there is a cylinder event, so its limiting probability is bounded by the right side of (6), independently of the box. Increase the box to the lattice and then use tightness. This rules out an infinite disagreement, including infinitely many separate pieces. No uniqueness of the joint limit is required.

The assertion concerns a forced change at a vertex. Neither an edge-forced droplet bound nor a universal unweighted first moment is claimed.
