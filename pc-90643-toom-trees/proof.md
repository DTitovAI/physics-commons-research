# An error-tree bound for the North-East-Centre rule

## 1. Result

In the independent one-sided error model of [PC-90643](https://openrsi.foundation/openrsi-physics/commons/p/PC-090643/),
$$
 p\le 1/613\quad\Longrightarrow\quad
 1-\rho(p)\le 3p(1-23/50)^{-2}(7/2)<0.059 .
$$
In particular $p_c\ge1/613$. This exceeds the partial milestone $1/1000$. The requested $1/100$ remains open here.

The baseline $1/12000$ is Theorem 3 of Swart, Szabó and Toninelli [1]. We use their earlier explanation-graph and pole approach [2] in a specialized form proved below. The change in counting is to project a certificate to a rooted tree on the actual errors, discard the interiors of all paths, and charge each displacement against two length budgets. We also remove duplicate choices of outgoing labels.

## 2. A certificate with three matchings

Start at the all-one state at time $-T$ and suppose the origin at time zero is zero. Represent a space-time vertex $(i,j,t)$ by $(i,j,-t-i-j)$. Its three predecessors in the dynamics are now obtained by adding one of the three unit vectors $e_s$. At each reached zero which is not an error, select two distinct zero predecessors, once per vertex. Stop at every error. The resulting finite, rooted, directed acyclic graph goes upwards in coordinate sum. Its sinks are **distinct sites** of genuine errors, since the initial layer contains only ones.

Here is a convenient version of the splitting argument of [2, Section 4, Theorem 33 and Lemma 36]. Begin with a pole at the origin and one token of each colour $s=1,2,3$ there. In every weak component of the remaining graph maintain exactly one token of each colour. Delete non-sinks, working in increasing coordinate sum, keeping all sinks. At a deleted vertex send each resident token of colour $s$ to a selected child on an axis different from $s$. There is always such a choice. These moves are called ordinary steps.

Because no incoming neighbours of the deleted vertex remain, deleting it leaves either one or two components in its old component. Each contains a child. In the split case, after moving resident tokens each colour is present on exactly one side. Add a new pole at the deleted vertex. For each colour send a new token on its first step to the child on the side missing this colour. These three special first steps use at most the two selected axes. All further steps are ordinary. This proves the invariant, also when some tokens were elsewhere or when a new pole shares the original location.

At termination every sink has one token of each colour. Join poles to sinks by their token paths, treating distinct poles as distinct vertices even at the same location. Each colour yields a perfect matching. Take just the connected component of this bipartite multigraph containing the initial pole $o$. It still has perfect matchings, with $m$ poles and $m$ distinct sinks. The initial pole has no special step. If the root itself is an error, its three paths have length zero.

Let $\ell_{Ps}$ count the ordinary steps from pole $P$ in colour $s$. For $P\ne o$, let $r_P$ count the special first steps along their own colour axis, and put $d_P=2-r_P\ge0$, $D_0=\sum_{P\ne o}d_P$. For a displacement $v$ put $L_s(v)=\sum_i v_i-3v_s$. This gives 1 on each ordinary step and gives $-2$ on a special own-axis step. Summing the increments over all paths gives zero, since $\sum_s L_s=0$ at each pole and each sink. Thus
$$
 \sum_{P,s}\ell_{Ps}=3(m-1)-3D_0 . \tag{1}
$$

## 3. From paths to a tree

Choose a colour $c$ with $\sum_P\ell_{Pc}\le m-1-D_0$. Denote the endpoint in colour $s$ by $y_{Ps}$. Contract each matching edge of colour $c$ onto its sink. For each $s\ne c$ draw an arrow
$$
 y_{Ps}\longrightarrow y_{Pc}.
$$
Every vertex has indegree two and outdegree two, and exactly one outgoing arrow of each remaining colour. Loops and parallel arrows are allowed. The graph is weakly connected and balanced, hence strongly connected. Indeed the set reachable from a vertex has no outgoing edge to the complement, and balance forbids any entering edge. Choose a spanning out-tree from $y_0=y_{oc}$. Its root offset is nonnegative in the two coordinates other than $c$, with $(y_0)_c=0$ and $|y_0|_1=\ell_{oc}$. Each nonroot tree vertex corresponds to exactly one noninitial pole via its colour-$c$ match. Each tree vertex has two distinct possible outgoing slots labelled by $s\ne c$.

For a selected arrow of colour $s$ let $\Delta$ be child minus parent and $k$ the third axis. With $i,j$ the first-step axes of colours $c,s$ at the child's pole $P$, respectively,
$$
 \Delta=e_i-e_j+u-v,\qquad
 u,v\ge0,\quad u_c=v_s=0,\quad
 |u|_1=\ell_{Pc},\quad |v|_1=\ell_{Ps}.
$$
In particular $\Delta_c\le1$, $\Delta_s\ge-1$ and $\Delta\ne0$. Define
$$
 I=[\Delta_c=1],\quad J=[\Delta_s=-1],\quad t=\Delta_k+I-J ,
$$
$$
 A=\Delta_s+J+t_+,\qquad
 B=-\Delta_c+I+(-t)_+ ,\qquad t_+=\max(t,0).
$$
The charges are nonnegative and satisfy
$$
 A\le\ell_{Pc}+d_P,\qquad B\le\ell_{Ps}+d_P . \tag{2}
$$
To see this, at $e_i-e_j$ the two charges are both zero for $i=j$ and for $(i,j)=(c,s),(c,k),(k,s)$. For the other three ordered pairs both are one and $d_P\ge1$, as neither of these two first steps matches its own colour. Now $A-B=\sum_l\Delta_l$. Adding $e_s$ increases $A$ by at most one, including when $J$ drops from 1 to 0, in which case $\Delta_s+J$ is unchanged and $t$ increases by one. Adding $e_k$ also increases $A$ by at most one. Either addition cannot increase $B$. Subtracting $e_c$ or $e_k$ cannot increase $A$ and increases $B$ by at most one. This proves (2).

Charge the root $A_0=|y_0|_1,B_0=0$. Let $A_*,B_*$ be the totals including the root. All colour-$c$ lengths are used once and the other selected lengths are a subset of the remaining lengths. Equations (1) and (2) give
$$
 A_*\le m-1,\qquad A_*+B_*\le 3(m-1)-D_0\le 3(m-1).
$$
For $0<a\le b<1$, the product of root and arrow weights is therefore
$$
 a^{A_*}b^{B_*}=(a/b)^{A_*}b^{A_*+B_*}\ \ge (ab^2)^{m-1}. \tag{3}
$$

## 4. Removing the ambiguity of slots

At fixed $c$ assign to a displacement $\Delta$ the weight $W_s=a^A b^B$ in slot $s$ when $\Delta_c\le1,\Delta_s\ge-1$ and $\Delta\ne0$, and zero otherwise. No other restrictions on arrows will be needed. Put $U=(1-a)^{-1}, V=(1-b)^{-1}$. For each slot the total weight is
$$
 K=(1+U)(1+V)(U+V-1)-1. \tag{4}
$$
Indeed fixing $\Delta_s,\Delta_c$ leaves $t$ free over all integers. The factors sum the charges $\Delta_s+J$, $-\Delta_c+I$ and the two signs of $t$. The origin contributes one before deletion.

Let $J_0$ be the sum over displacements of the smaller of the two slot weights. Then
$$
 J_0=(V+a)U^2-1+2UV+bV. \tag{5}
$$
For details, write $m_1,m_2$ for the transverse coordinates. Both must be at least $-1$ for overlap. Sum over $\Delta_c=-l$, $l\ge0$, and $\Delta_c=1$.
* For both transverse coordinates nonnegative, the common weights are $a^{m_1+m_2}b^l$ and $a^{m_1+m_2+1}$ respectively. Their sum over sites is $(V+a)U^2-1$ after deleting zero.
* For one coordinate $-1$ and one $j\ge0$ the smaller weights are $a^j b^{l+1}$ and $a^j$. For instance at $-l$ the slot with transverse coordinate $j$ charges $(j,l+1)$ and the other charges $((j-1)_+,l+[j=0])$. Summing both choices gives $2U(bV+1)=2UV$.
* For two coordinates $-1$ the weights are $b^{l+2}$ and $b$, giving $bV$.

Forget the slots of the witness tree, retaining displacements. At every vertex choose the assignment of its actual children to distinct slots that maximizes the product of weights. Choices at different vertices are independent **as combinatorial choices** because there is no constraint on outgoing labels from the incoming label in our relaxed count. The maximum is at least the weight in (3). It need not itself represent any system of paths.

For one child the sum of maximal weights is $L=2K-J_0$. For two children the displacements must be distinct. For an unordered pair $d,e$ take the maximum of $W_1(d)W_2(e)$ and $W_2(d)W_1(e)$, using 1 and 2 here just to index the slots. Summing the maximum costs at most
$$
 D=K^2-J_0^2/2 .
$$
Indeed, sum over ordered pairs and divide by two. The sum of the two products divided by two totals $K^2$, while their minimum is at least $\min_s W_s(d)\min_s W_s(e)$. Including diagonal pairs in this upper bound is safe since the maximum is nonnegative. Child subtrees can be identified by their displacements.

## 5. The probability sum

Every bad root has at least one such witness. There are only countably many finite embedded trees. Before relaxing any positions the $m$ errors in a witness are distinct and a specified set has probability $p^m$ of being all errors. No absence of other errors is imposed. By (3) this cost is at most $p\,x^{m-1}$ times its maximized weight, where $x=p/(ab^2)$. This is a union bound over trees, without a multiplicity for the discarded paths. **Only after this bound** allow repeated positions away from siblings in the positive weight sum. No independence assertion for repeated sites is used.

The root offset sums to $U^2$, and there are at most three choices of $c$. The sum of descendant weights for height at most $n$ is bounded recursively by
$$
 R_0=1,\qquad R_{n+1}=1+xL R_n + x^2D R_n^2 .
$$
This uses one factor of $x$ per edge. Depth may increase to infinity by positivity. Use
$$
 a=23/50,\quad b=11/20,\quad p=1/613 .
$$
Exactly $K=178778/6561$, $J_0=115808/6561$, $L=241748/6561$, $D=25255826852/43046721$. At $R=7/2$,
$$
 R-1-xLR-x^2DR^2=
 \frac{79585876678879805}{250563284231373023922}>0.
$$
It follows by induction that $R_n\le7/2$ also at every smaller $p$. Thus the finite-horizon failure probability is at most $3pU^2(7/2)<0.059$ uniformly in $T$. The trajectories from all ones decrease to the maximal trajectory by monotonicity, so the same inequality holds in the limit. This proves the claim.

## 6. Limit of this count

Parameter tuning alone cannot make this particular scalar majorant work at $p=1/100$. A finite positive supersolution requires $1\ge x(L+2\sqrt D)$ by dividing by $R$ and using $1/R+x^2 D R\ge2x\sqrt D$. Since $J_0\le K$, we have $L\ge K$, $D\ge K^2/2$. Formula (4) gives $K\ge UV^2$ because $U+V-1\ge V$ and $(1+U)(1+V)V-1\ge UV^2$. Consequently
$$
 \frac{L+2\sqrt D}{ab^2}\ge
 \frac{1+\sqrt2}{a(1-a)b^2(1-b)^2}\ge64(1+\sqrt2)>100.
$$
This obstruction is only to the displayed summation with unrestricted descendant subtrees. It is no upper bound on the actual critical probability.

## Sources

1. J. M. Swart, R. Szabó and C. Toninelli, [Peierls bounds from random Toom contours](https://arxiv.org/abs/2501.09660), v1, Theorem 3 and Section 4.
2. J. M. Swart, R. Szabó and C. Toninelli, [Peierls bounds from Toom contours](https://arxiv.org/abs/2202.10999), v3, especially Section 4 on graph construction and Lemmas 13–14 on maximal trajectories.
3. I. Hartarsky and R. Szabó, [Subcritical bootstrap percolation via Toom contours](https://arxiv.org/abs/2203.16366), previous quantitative work.
4. Y. Ma, [proposal 4990](https://github.com/OpenRSI-Foundation/physics-commons/issues/4990), task and partial milestone.
