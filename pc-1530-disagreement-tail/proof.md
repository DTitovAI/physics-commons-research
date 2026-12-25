# Exponential tails under partial edge resampling

**PC-1530.** Fix $d\ge 2$, the weight law $\nu$ of the question and $0<p\le 1$. Matchings minimize total dimer and monomer cost. The two copies share all monomer costs. Each dimer cost in the second copy is independently refreshed with probability $p$. Let $L$ count differing dimers and changed monomers in the disagreement component at zero, with the convention $L=0$ off the disagreement. We prove exponential bounds in both directions. No assertion is made about the existence of an exact limiting exponential rate or about a rate uniform as $p$ tends to zero.

[Krishnan and Ray](https://arxiv.org/abs/2406.13089), Theorems 1.1 and 1.3 and Question 7.2, establish the measurable periodic limit under the given law hypotheses, give qualitative finiteness, and ask for a tail estimate. We use Theorem 1.1 for identification of the joint limit. The quantitative argument below is finite and uses only atomlessness, independence and the specified positive upper tail. The earlier [PC-1528 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/7860) also compares finite matchings along alternating paths. Its box approximation and its conclusions are not prerequisites.

## Constants and bound

Set $D=2d$. Choose $T>0$ so large that
$$
 \rho=\nu((T,\infty)),\qquad
 D\,2^{2(D+1)}\rho^{1/(4(D+1))}\le 1/2.
$$
Set $h=\nu((2T,\infty))>0$, $B=D(ph)^{-(2D-1)}$ and $r=B/(1+B)<1$.
Take $t>\max(1,a)$ where $(a,\infty)$ is the support interval. Write
$$
 u=\nu((t,t+1)),\quad v=\min\{\nu((t,3t/2)),\nu((2t+2,\infty))\},\qquad
 b=u^{D+1}(pv^2)^D>0.
$$
For each integer $k\ge4$, with $m=\lfloor(k-2)/2\rfloor$,
$$
 b^{k+1}\ \le\ {\mathbb P}(L\ge k)\
 \le\ 2\left(2^{-m}+r^{\lceil m/2\rceil}\right).                 \tag{1}
$$
In particular $-\log {\mathbb P}(L\ge k)$ is of order $k$.

## A stopped traversal on a finite torus

Use side $n\ge 3$. Each optimum is almost surely unique by conditioning on an item in the difference of two candidate configurations. Use the letters A and B as colours on the edges used by just one of the two optima. Each vertex has at most one edge of each colour. From zero prescribe a first colour and follow the unique edge of that colour, then alternate. Stop if the required edge is absent or **before** a step would revisit a vertex. Thus a cycle of $l$ edges gives $l-1$ traversed edges. On an open path the two choices of first colour cover its two portions from zero, one of which can be empty.

Call an edge good if its two ends and all their neighbours have vertex costs at most $T$. For a fixed first colour let $N$ count the good steps of this traversal. We prove, even conditionally on the vertex costs (almost surely), that
$$
 {\mathbb P}(N\ge j)\le B\,{\mathbb P}(N=j-1)
 \quad (j\ge1).                                                     \tag{2}
$$

Partition the event on the left by the undirected edge $e=xy$ of its $j$-th good step and by the colour $C$ using it. For **fixed** $e,C$ consider the following random operation. In copy $C$ replace the costs of all edges incident to $x$ or $y$ by independent draws from $\nu$ conditioned to exceed $2T$. Keep every other cost, including all costs in the opposite copy. There are at most $2D-1$ replacements.

On this part of the event, no new optimum in copy $C$ can use any of these edges. Replacing any such selected edge by two monomers strictly improves its cost. On the graph with $x,y$ removed the old optimum minus $e$ is the unique optimum, since any competitor there could have been completed by $e$ in the old graph. Thus the only change to the dimer sets is deletion of $e$. Every step before $e$ is preserved, and there is now no edge of the required colour at its departure vertex. This includes an empty prefix, and applies also when the old component was a cycle. Goodness depends only on vertex costs. The new traversal has exactly $j-1$ good steps.

Here is the measure comparison that permits selection of a step using the entire configuration. Given vertex costs, edge-cost pairs have independent common law
$$
 Q=(1-p)\operatorname{diag}(\nu)+p\,\nu\otimes\nu.
$$
Under the operation at a fixed edge and colour, applied to the **unrestricted** input law, each affected pair has law at most $(ph)^{-1}Q$ as a measure, since the kept coordinate has law $\nu$ and the new draw has density at most $1/h$ relative to $\nu$. Products give the factor $(ph)^{-(2D-1)}$. Restricting the input measure to the specified event without renormalizing only decreases the output measure.

For any output, the stop vertex and the next required colour are determined by its traversal. Thus at most $D$ pairs $(e,C)$ are consistent with the stated output property, as the missing edge must be incident to this stop vertex and have this colour. Bound each input part by the comparison factor times the original probability of its output property, including that incidence and colour. Summing gives (2). In particular we have not conditioned the edited costs to be unbiased given the path. Rearrangement of (2) yields ${\mathbb P}(N\ge j)\le r^j$.

## Counting the other steps

A simple path of $m\ge1$ edges has at most $(D+1)(m+1)$ sites in the union of its closed vertex neighbourhoods. Each site costing more than $T$ spoils at most $2(D+1)$ path edges because the path is simple. If at least $m/2$ edges are bad, at least $m/(4(D+1))$ such sites are needed. For a deterministic path, take a union bound over subsets of these sites and use independence. There are at most $D^m$ paths from zero. The probability of any such bad path is at most
$$
 D^m 2^{2m(D+1)}\rho^{m/(4(D+1))}\le 2^{-m}.
$$
On the complementary event a traversal of length at least $m$ has at least $\lceil m/2\rceil$ good steps. This proves the one-colour upper bound. An open component adds two changed monomers to its edge count. A cycle adds none. For $L\ge k$ at least one of the two traversals therefore has length at least $m$ as in (1).

## Limit and lower bound

The two weights together have the intended joint local limit by construction. Along any joint subsequential limit of costs and matchings, each marginal matching is the canonical measurable function of its own costs by Theorem 1.1 cited above. This determines the joint law. Tightness follows from marginal tightness. Existence of a specified number of traversal steps is a finite-neighbourhood event in discrete partner coordinates, so its probability passes to this limit. The implication from $L\ge k$ to a long traversal holds also for an infinite path. This gives the upper half of (1).

Fix a straight segment of $k$ edges from zero. On the segment and its neighbours require all monomer costs to lie in $(t,t+1)$. Require every edge incident to the segment to be refreshed. Assign alternating colours to the segment edges. In each copy require its own segment edges to cost in $(t,3t/2)$, and every other incident edge to cost more than $2t+2$. All high edges are excluded by the two-monomer comparison. The low edges in each copy are disjoint and each is strictly cheaper than the two monomers, so each is forced. These implications hold on every sufficiently large torus and pass to the limit, or follow directly by finite exchanges. The segment gives $L=k+2$. There are at most $(D+1)(k+1)$ vertex requirements and $D(k+1)$ edge-pair requirements, each of probability at least $u$ and $pv^2$ respectively, independently across items. This gives the lower half of (1).
