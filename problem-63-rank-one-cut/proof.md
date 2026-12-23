# Forest edge covariance across a rank-one cut

## Prior results and scope

Scott Schubr, [*Stable stars, rank-one replacement and negative edge correlation in random forests*, first edition, 20 November 2026](https://doi.org/10.5281/zenodo.24404885), [second edition, 16 December 2026](https://doi.org/10.5281/zenodo.25314130) (LO-2026-0160), also [LO-2026-0158](https://doi.org/10.5281/zenodo.24472576), has priority for the replacement and overlapping signs. The [curator's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/5208#issuecomment-7981598475) identifies Corollary 4.1 and Theorem 4.2 for exact rank-one replacement, Theorems 2.2 and 3.1 for incident-edge nonpositivity on arbitrary positively weighted graphs and strictness exactly on a common cycle, and Theorem 6.1 via Theorem 5.3 for strict negativity on product-weighted complete graphs. Equation (20) there gives a different lower bound. The contributions here are the direct determinant and differentiation proof without Grassmann variables, the short spectral decomposition for four terminals, and the explicit quantitative bounds in [the product calculation](product.md). No priority for those sign results is claimed.

For comparison, combine Schubr's rank-one replacement theorem with Bo Chen's [#782](https://github.com/OpenRSI-Foundation/physics-commons/issues/782). Replacement preserves the marked partition sums up to a common positive factor, so it preserves their covariance sign. The reduced graph has independent exterior sites and retains the arbitrary terminal edges. Each positive site weight multiplies the same terminal vector. Thus two positive columns give at least two such sites, each with four positive spokes when the four rows are nonzero. This is exactly the strict case of #782. The weak sign covers degeneracies. The four-terminal sign and the stated strictness therefore follow already by composition. Yohtaro Soga's [10 December supplement to #150](https://github.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-7586051210), [accepted on 11 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-7625955618), covers rank-one $K_{4,n}$ for $n\ge2$ with positive ordinary weights and independently chosen marked weights.

Zhipeng Chen, Jingyi Zhan, Qisheng Wang and Haolun Tang, *Stable Vertex Marks and Negative Correlation in Weighted Forests*, [September record](https://doi.org/10.5281/zenodo.22856937) and [October record](https://doi.org/10.5281/zenodo.23181238), predate the freeze. Both public records describe supporting materials on stable vertex marks and weighted forests. The more specific credit for the strongly Rayleigh vertex-star result and adjacent-edge nonpositivity for all weights follows the [curator's report](https://github.com/OpenRSI-Foundation/physics-commons/issues/5208#issuecomment-7981598475) of Schubr's second edition. The record descriptions alone do not establish those theorem statements. Kevin Purbhoo's concurrent [*Negative correlation for spanning forests*](https://arxiv.org/abs/2612.21051v1), 13 December 2026, Theorem 1.2, is credited in the same report for nonpositivity for every adjacent pair at nonnegative weights.

This update records priority after the original derivation. The cut-off for mathematical inputs is 10 November 2026. The December issue statements, the bibliographic records and the curator's theorem references are used here to compare scope only. The proof does not invoke the later papers or later Commons results.

## Statement

Take the unrooted forest measure of [Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) on a finite graph with nonnegative edge activities. Each forest has weight the product of its edge activities, including the empty product. Fix distinct edges $e,f$ of positive activity. Let $T$ be their endpoints and $I$ all other vertices.

**Theorem.** Suppose the matrix of activities from $T$ to $I$ has rank at most one. Missing entries are zero and parallel activities across the cut are summed. There is **no restriction** on edges or activities within either part. Then
$$
\operatorname{Cov}(\mathbf 1_e,\mathbf 1_f)\le 0 .
$$
We give a nonnegative decomposition of the gap. In particular, for four distinct endpoints with nonzero rows across the cut, the inequality is strict if at least two columns are nonzero. With three endpoints it is strict if all three rows are nonzero.

The theorem includes a complete graph with product weights and arbitrary changes within each part. In a more general example, the vertices in $I$ can span any weighted graph, with every vertex of $I$ attached in the same proportions to the terminals. An unrestricted cut may have higher rank. This is a partial exclusion, leaving the general question open.

Let $Z$ be the forest sum and $Z_e,Z_f,Z_{ef}$ its formal activity derivatives, excluding the differentiated factors. The gap is $\Delta=Z_eZ_f-Z Z_{ef}$. The checker's inclusion sums contain activities, so its target numerator is $-w_e w_f\Delta$. By multiaffinity the value of $\Delta$ is independent of the two marked activities. Parallel copies can be combined because no forest uses two of them. If the marks themselves are parallel, their joint probability is zero and the conclusion is immediate.

## 1. The polynomial of the interior

For a nonzero rank-one cut write its entries as $a_i x_v$ with $i\in T$, $v\in I$ and nonnegative factors. First take strictly positive factors. Put $t=\sum_i a_i$ and $R=\sum_v x_v$. For a forest $F$ on the interior let $w(F)$ be its weight and $m_C=\sum_{v\in C}x_v$ for each component, including isolated vertices. Define the polynomial with variable $s$
$$
A(s)=\sum_F w(F)\prod_C(1+s m_C).
$$
This is the forest sum when all terminals have been contracted to one vertex, with no remaining terminal edges and with its incident activities set to $s x_v$.

**Lemma.** We have $A(s)=A(0)\prod_{\nu}(1+s\mu_\nu)$ for positive real $\mu_\nu$, with $\sum_\nu\mu_\nu=R$ and as many factors as positive $x_v$.

Write $L_I$ for the weighted interior Laplacian, $D_z=\operatorname{diag}(z_v)$ and $\partial_v=\partial/\partial z_v$. The multivariate version of $A$ with factors $1+\sum_{v\in C}z_v$ is
$$
\left[\prod_{vw\in E(I)}(1-w_{vw}\partial_v\partial_w)\right]\det(\mathrm{Id}+L_I+D_z).\tag{1}
$$

Indeed, in a tree component mark either one vertex with weight $1+z_v$ or one edge with weight $-1$ in addition to its activity. Their signed sum is the required factor because a tree has one more vertex than edges. All marked edges form a matching. Deleting them gives rooted trees with their endpoints as prescribed roots and other roots marked at vertices. For fixed prescribed roots the rooted forest sum is the principal minor deleting these roots, exactly the indicated mixed derivative by the rooted matrix-tree formula. One can add a sink with optional edges of weight $1+z_v$ and take that sink and the prescribed vertices as roots. After removing the sink each resulting tree contains one prescribed or optional root. Restoring the matching is reversible because its distinct endpoints belong to different trees. This proves (1).

The determinant is multiaffine and stable, meaning nonzero when all variables have positive imaginary parts. Its matrix then has positive definite imaginary part. For clarity, a factor $1-w\partial_i\partial_j$ preserves this property for a multiaffine stable polynomial $p$ and $w\ge0$. Either $q=\partial_i p$ is identically zero or it is stable, by taking the locally uniform limit of $p|_{z_i=iM}/(iM)$ as $M\to+\infty$ and applying Hurwitz's theorem. The latter conclusion follows also by restricting to complex lines through any putative interior zero. In the nonzero case $p/q$ has positive imaginary part since it is $z_i$ minus a root outside the upper half-plane. Also $(\partial_j q)/q$ has nonpositive imaginary part by the same one-variable argument, allowing a constant. Therefore $(p-w\partial_j q)/q$ cannot vanish. Apply this to every factor of (1). Specialization $z_v=s x_v$ yields a real polynomial with real roots, all negative by positivity. Zero $x_v$ follow by a limit. The empty forest realizes the maximum degree, and $A'(0)=RA(0)$. This proves the lemma.

## 2. Reduction to independent vertices

The following step accounts for the absence of root factors in the original model. With $T$ kept separate, omit all direct terminal edges for now. Write $e_q$ for the elementary symmetric polynomial of degree $q$ in the terminal masses, zero above their number. For at most four terminals, the partition sum divided by $A(t)$ is
$$
1+e_2 h+e_3 j+e_4 k.\tag{2}
$$
The same coefficients work when any terminals are merged, adding their masses and keeping $t$ fixed. Put
$$
\ell_i=\frac{\mu_i}{1+t\mu_i},\quad h_i=\mu_i\ell_i,\quad
h=\sum_i h_i,\quad P=\sum_i h_i\ell_i,\quad B=\sum_i h_i\ell_i^2,\quad
L=h-tP=\sum_i\ell_i^2 .
$$
Then
$$
j=t h^2+P,\qquad k=t^2h^3+3t hP-h^2+2B.\tag{3}
$$

To prove this first fix the interior forest and contract its components. For the moment replace the $\mu_i$ by their component masses $m_i$ in these definitions, and $A$ by $A_F(s)=\prod_i(1+s m_i)$. The sum of activities of edges to terminal $r$ from component $i$ is $a_r m_i$. A component touching zero or one terminal contributes $1+t m_i$. After division by all these factors, a component joining a set $S$ of $q\ge2$ terminals contributes
$$
h_i m_i^{q-2}\prod_{r\in S}a_r .
$$
The incidence graph of these joins must be acyclic. For at most four terminals the possible multisets of join sizes, apart from no joins, are
$2,3,4,(2,2),(3,2),(2,2,2)$.
The one-join contributions are immediate. Two specified size-two joins at distinct interior vertices give $2t e_3-2e_4$. Indeed overlapping pairs give $2\sum_{|S|=3}(\sum_{r\in S}a_r)\prod_{r\in S}a_r$ and disjoint pairs add $6e_4$. A specified size-three join and a specified pair give $3t e_4$ by connecting the missing terminal to any of the other three. Three labelled pairs form a labelled-edge spanning tree and give $6t^2e_4$ by the four-vertex tree formula (or by summing the four stars and twelve paths). Consequently
$$
\begin{aligned}
j&=\sum_i m_i h_i+2t\sum_{i<l}h_i h_l,\\
k&=\sum_i m_i^2 h_i-2\sum_{i<l}h_i h_l
 +3t\sum_{i\ne l}m_i h_i h_l
 +6t^2\sum_{i<l<r}h_i h_l h_r.
\end{aligned}
$$
Using $m_i=\ell_i+t h_i$ and $h_i(1-t\ell_i)=\ell_i^2$ gives (3).

The apparently nonlinear formulas commute with summation over forests for a specific reason. With $s$ in place of $t$ and derivatives in $s$, they satisfy
$$
A_F h=(R A_F-A_F')/s,\quad
A_F j=(R-\partial_s)(A_F h),\quad
A_F k=(R-\partial_s)(A_F j).
$$
In fact $h'=-P$, $P'=-2B$ and $A_F'/A_F=R-sh$. The three operations are linear and $R$ is common to every forest. Summing with weights $w(F)$ thus gives the same rule starting at $A$. The lemma permits computing the coefficients by the product with $\mu_i$ in place of $m_i$, as claimed. In particular one may replace the entire interior by independent vertices of masses $\mu_i$ up to the common multiplier $A(0)$ for these terminal forest sums.

## 3. Signs after allowing every terminal edge

Two quantities used below have manifest signs:
$$
\begin{aligned}
C&=h^2+t h j-k=2(hL-B)\ge0,\\
Y&=j^2-h k=h^2L+P^2-2hB\\
 &=\sum_i(h-h_i)^2\ell_i^2+2\sum_{i<l}h_i h_l\ell_i\ell_l\ge0.
\end{aligned}
$$
All direct terminal edges can be restored by summing over their acyclic subsets. For each subset contract its edges and apply (2) to the resulting terminal masses. For the two marked derivatives the designated edges are forced, with their weights removed. This gives the following identities. The accompanying [symbolic check](identities.py) constructs both sides from these rules and verifies every coefficient.

**Three terminals.** Let the masses be $a,b,c$, mark $ab,ac$ and denote the activity on $bc$ by $u$. Then
$$
\Delta/A(t)^2=bc\big[L+(b+c)P+bc h^2\big]+u(1+2bc h)+u^2 .
$$

**Four terminals.** Let the masses be $a,b,c,d$, mark $ab,cd$ and denote the activities on $ac,ad,bc,bd$ respectively by $u,v,w,x$. Define
$$
G(z;r,s;m,n)=mn\big((L+(m+n)P+rsC+mn h^2)z+Lz^2\big).
$$
The arguments $r,s$ refer to the endpoints of the direct edge, $m,n$ to its complement. Expansion yields
$$
\begin{aligned}
\Delta/A(t)^2={}&
\big[(u+ac h)(x+bd h)-(v+ad h)(w+bc h)\big]^2\\
&+abcd[C+(a+b)(c+d)Y]\\
&+G(u;a,c;b,d)+G(v;a,d;b,c)+G(w;b,c;a,d)+G(x;b,d;a,c)\\
&+P\big[b(du-cv)^2+a(dw-cx)^2+d(bu-aw)^2+c(bv-ax)^2\big]\\
&+ux[1+2h(ac+bd)+u+x]+vw[1+2h(ad+bc)+v+w].
\end{aligned}
$$

For a direct way to check the expansion, let $D_{ij}$ be the normalized sum with the two marked edges fixed absent or present according to $i,j\in\{0,1\}$, omitting marked factors. Then $\Delta/A^2=D_{10}D_{01}-D_{00}D_{11}$. For example,
$$
D_{10}=1+e_2(a+b,c,d)h+(a+b)cd\,j
 +(u+w)(1+(a+b+c)d h)+(v+x)(1+(a+b+d)c h)+(u+w)(v+x).
$$
Interchange the two pairs for $D_{01}$. Also $D_{11}=1+(a+b)(c+d)h+u+v+w+x$. For $D_{00}$ use (2) for no edges, four single contractions, six double contractions and four spanning trees of the four-edge cycle. These rules involve at most sixteen subsets per sector.

Every summand is nonnegative. With all terminal masses positive, $C>0$ as soon as two $\mu_i$ are positive, and $L>0$ as soon as one is positive. This gives the strictness assertions. The zero cut and zero factors follow by continuity, or by using the formulas with the unused masses zero. If all cross activities vanish one may take $x_v=0$ and any positive terminal masses. This completes the proof.

The separate [product-weight note](product.md) retains quantitative estimates from the initial complete-graph calculation. It is not used in the proof above.
