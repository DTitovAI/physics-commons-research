# A triangle penalty for exact finite crystallization with a two-sided well

Denis Titov · Independent researcher · [PC-8674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8674)

## 1. Quantifiers and result

Use the energy $E_N=\sum_{i\ne j}V(|x_i-x_j|)$ with **ordered** pairs. Retain the assumptions of the question, including the infinite core below $\alpha$, $V(1)=-1$ and the zero tail beyond $\beta$. Here are sufficient conditions, including the endpoint values within the band. Write
\[
 0<\alpha<1<\beta,\qquad
 \frac{\alpha}{\beta}>2\sin(\pi/7),\qquad
 \theta_0=2\arcsin\frac{\alpha}{2\beta},\qquad
 K=\frac{6\beta}{\pi\alpha^2\sin\theta_0}.
\]
Assume that for some $k>K$,
\[
 1+V(r)\ \ge\ k|r-1| \qquad (\alpha\le r\le\beta).
\]
For every $N\ge1$ the minimum equals $-2A_N$, where
\[
 c_N=\lceil\sqrt{12N-3}\rceil,\qquad A_N=3N-c_N.
\]
Every minimizer lies in a rigid copy of the unit triangular lattice. In fact every finite-energy configuration satisfies
\[
 E_N\ \ge\ -2A_N +2(k-K)\sum_{\{i,j\}:\ |x_i-x_j|\le\beta}\big||x_i-x_j|-1\big|. \tag{1}
\]
For example, take $\alpha=19/20,\ \beta=21/20$. The ratio exceeds $2\sin(\pi/7)$ even using $\sin x<x$ and $\pi<22/7$. Here $\sin\theta_0>4/5$ and $K<3$. One can impose the lower bound with $k=3$, for instance using $V(r)=-1+20|r-1|$ on the band. This leaves a genuine interval of finite-cost compression. The conclusion concerns a sufficient class. It does not cover wells with a quadratic minimum or assert an optimal slope.

## 2. Geometry and a score

In a finite-energy configuration join *every* unordered pair of distance at most $\beta$, regardless of the sign of its energy. Denote the edge count by $e$. We have $\beta<\sqrt2\,\alpha$. No third vertex can lie on an edge, since $\beta<2\alpha$. Straight edges cannot cross. Otherwise their endpoints give a convex quadrilateral with some angle at least $\pi/2$, forcing the opposite diagonal to have length at least $\sqrt2\,\alpha$.

Every triple of band lengths forms a nondegenerate acute triangle. Each angle is at least $\theta_0$. Indeed the cosine of an angle opposite $x$ with adjacent sides $y,z$ is largest at $x=\alpha,y=z=\beta$, by the cosine rule and acuteness throughout the box of lengths. For two incident edges making an angle at most $\pi/3$, their other endpoints are separated by at most the longer of those edges, again by the cosine rule. They therefore form a triangle with the common endpoint. In particular seven neighbors would give a wedge of at most $2\pi/7<\theta_0$, an impossibility. Every three-cycle bounds an empty triangle. An interior vertex would be within $\beta$ of all three corners by convexity. The three successive angles about that vertex would all be acute and sum to $2\pi$. Hence each edge belongs to at most two three-cycles.

For a triangle $T$ and for the whole graph set
\[
 d(T)=\sum_{\theta\text{ in }T}(1-3\theta/\pi)_+,\qquad S=e-\sum_{T}d(T),
\]
summing over three-cycles. The three angle deviations from $\pi/3$ sum to zero, so $d(T)=(3/\pi)\max_\theta|\theta-\pi/3|$. Along the straight segment in length space from $(1,1,1)$ to the given sides, every angle stays in $[\theta_0,\pi/2)$. The partial derivative of the angle opposite $x$ in $x$ equals $x/(yz\sin\theta)$. The derivatives in the adjacent sides are this quantity times minus the cosines of the corresponding other angles, up to their ordering, by differentiation of the cosine rule. Thus all three absolute partial derivatives are at most $\beta/(\alpha^2\sin\theta_0)$. The mean-value bound and the incidence bound give
\[
 \sum_T d(T)\le K\sum_{\text{edges}} |r-1|,
 \qquad -E_N/2\le S-(k-K)\sum_{\text{edges}}|r-1|.
\]
The triangle penalties are attached to three-cycles. Upon deletion of a corner the entire penalty of its triangle disappears, even when the opposite edge survives. The estimate comparing penalties to physical bond costs is made only once, before any deletion.

## 3. Boundary induction

We prove $S\le A_N$ and, in the all-unit-edge case, show that equality for $N\ge3$ forces a triangulated disk. For one and two vertices the bound is immediate, with equality for a pair only if it is joined.

Here are the elementary rounding details. The sequence $A_n$ is strictly increasing since the increments of $c_n$ are at most two. For $m,n\ge2$,
\[
 c_m+c_n-c_{m+n-1}\ge4,\qquad A_m+A_n<A_{m+n-1}.
\]
For $m=2$ this follows from $c_{n+1}-c_n\le1$ for $n\ge2$ (check $n=2,3$ directly, then use decreasing increments of the square root). For $(3,3)$ the difference is $6+6-8$. For $m\ge3,n\ge4$ the unrounded difference is increasing in each index by concavity and is at least $\sqrt{33}+\sqrt{45}-\sqrt{69}>4$. Rounding reduces it by less than one. This handles disconnected configurations by adding component scores (a singleton has score zero), and cut vertices by splitting into two smaller induced subgraphs sharing just that vertex. Every edge and every three-cycle belongs to exactly one part. In both cases the inequality is strict.

For a remaining graph, the outer boundary is a simple polygon of $b$ vertices by two-connectivity. Euler's formula gives $e\le 3N-3-b$, with equality precisely when every bounded face is triangular. This proves both assertions if $b\ge c_N-3$.

Otherwise $b\le c_N-4$. Put $n=N-b$. Then $n\ge1$ since $c_N\le N+3$ by $(N-3)^2\ge0$. Also
\[
 12n-3>(c_N-1)^2-12(c_N-4)=(c_N-7)^2,\qquad c_n\ge c_N-6.
\]
Let $h$ count edges between boundary vertices other than polygon sides, and $q$ count edges from the boundary to the interior. The number of successive fan angles *inside* the polygon at boundary vertices is
\[
 F=\sum_{\partial}(\deg-1)=b+2h+q.
\]
These angles total $(b-2)\pi$, including any reflex sectors. For each angle use $1\le3\theta/\pi+(1-3\theta/\pi)_+$. Every positive penalty here occurs at a distinct triangle corner by Section 2. All their triangles disappear on deleting the boundary. If $D$ denotes the entire sum of deleted triangle penalties and $S'$ the residual score, then
\[
 F\le 3b-6+D,\qquad
 S-S'=b+h+q-D=F-h-D\le 3b-6-h.
\]
Using induction gives $S\le 3n-c_n+3b-6\le A_N$. This argument also applies when the residual configuration has several components or holes.

If all edges are unit and equality holds, all inequalities must be equalities. In particular the residual score equals $A_n$, and all fan angles are $\pi/3$ (there are no positive penalties and any larger angle makes the bound strict). Consecutive rays therefore bound equilateral triangular faces. Every bounded face touching the boundary is of this type. A bounded face with no boundary vertex persists upon deletion since its entire boundary remains. Such faces are triangular by induction, with none possible for $n<3$. This proves the disk assertion. Its faces connect across edges, as seen by a path through the polygon interior avoiding vertices. Starting with one face, successive unit equilateral triangles across edges all lie on the same unit triangular lattice.

## 4. Sharpness and attainment

In the unit triangular lattice only nearest neighbors are in the band. Start with the origin and fill concentric graph-distance hexagons. After $j$ full rings there are $N_j=1+3j(j+1)$ sites and $c_{N_j}=6j+3$. Add the next ring cyclically starting immediately after one corner and ending at that corner. For $j\ge1$ each noncorner has two neighbors in the old hexagon and each corner has one. Each site after the first also joins its predecessor, and the last closes the ring. The increments of $e$ are three except for increments of two at
\[
 t=1,\ j+1,\ 2(j+1),\ 3(j+1),\ 4(j+1),\ 5(j+1).
\]
These are exactly the jumps of $c_{N_j+t}$, obtained by passing $(6j+3+\ell)^2$ for $\ell=0,\ldots,5$ in $(6j+3)^2+12t$. For the first ring the six edge increments are $1,2,2,2,2,3$, also the increments of $A$. Thus every prefix attains $e=A_N$. This establishes existence even with discontinuous endpoint values. From (1), equality in the energy requires all edges unit and $S=A_N$, settling all minimizers including $N=1,2$.

## 5. Relation to prior work

The finite contact number and the boundary-layer idea are classical. Compare [Del Nin and De Luca, Theorem 3.5](https://arxiv.org/abs/2305.06449) for the one-sided affine soft disc, [Au Yeung, Friesecke and Schmidt](https://arxiv.org/abs/0909.0927) for short-range potentials and a macroscopic Wulff shape, and [Kreutz and Ziereis](https://arxiv.org/abs/2604.19239) on polycrystalline limits. The proposed step here is a two-sided length estimate on the **sum of triangle penalties** followed by an exact finite induction on the penalized score. It deals with a compressed edge opposite a narrow fan angle without charging its length again on later layers. No classification from those papers is required in the proof. Priority beyond the sources compared is open to review.
