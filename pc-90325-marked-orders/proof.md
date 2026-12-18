# A sharp two-branching-vertex theorem and a six-state reduction for Markov response

Denis Titov · Independent researcher

## 1. Statements

Use the tail-to-head convention of [PC-90325](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90325). A tree directed into $r$ takes one outgoing arc from every other vertex. Give it probability proportional to the product of its positive rates. Write $P_{re}$ for its arc marginals, and $M^\alpha$ for the zero-one matrix of a family choosing one tree for each root. A family is **exposed** if one real arc score vector makes each chosen tree strictly best at its root. It is uniquely constructable, since any different family has strictly smaller sum of scores over roots and thus different total counts.

The directed matrix-tree formula and differentiation of the log normalizer give
$$
x=(I-\mathbf1\pi^\top)P d.
$$
Consequently it suffices for PC-90325 to mix $[M^\alpha d]$ to $[P d]$, where brackets quotient out constant vectors. In particular the coefficients may depend on $d$.

**Theorem 1 (rate-only threshold).** If at most two vertices have more than one distinct successor, **one distribution on exposed families reproduces the entire matrix $P$**, for every finite size, every positive rate assignment and labeled parallel channels. Two is the largest universal threshold for this stronger assertion, even after centering. The negative half is Hu's five-state example.

**Lemma 2 (tail subset test, a special case of Zhang and Cui).** In a least failure of the exposed fixed-drive assertion, minimizing vertices and then arcs, every nonempty set $I$ of tails satisfies
$$
|E_I|\le |I|+|I\cup N^+(I)|-2,\qquad E_I=\{e:\operatorname{tail}(e)\in I\}.
$$
This is contained in [Zhang and Cui, #3129, Theorem 2](https://github.com/OpenRSI-Foundation/physics-commons/issues/3129), which also counts weak components. We include the directional argument below to apply the test on a specified six-state graph. We claim no priority for the bound.

**Theorem 3 (finite extension).** Of the 200 isomorphism types of strong simple orientations on six vertices with ten arcs and minimum undirected degree three, 100 satisfy the exposed fixed-drive assertion by the certificates below. The other 100 are unclassified here. The direct certificates add 83 orientations beyond the 17 detected by the tail test. The density part of this result uses the earlier five-state and cycle-rank-four bounds in [Zhang and Cui, §§1–8](https://github.com/DelicateNorman/steady-response-hull/blob/b786eef184a90d185c74a68d498f55d5844aeb3a/proof.md), abbreviated ZC. Those bounds are used as published mathematical inputs, subject to their own verification. Theorem 1 and the 85 direct certificates are independent of these inputs.

A failure with exposed families alone need not disprove PC-90325. We do not assume exposure and unique constructability coincide.

## 2. A marked choice on a laminar tree

A finite set of positive-weight leaves is partitioned into return leaves and cross leaves. The crosses have total weight one. Fix any laminar collection of nonempty subsets (two are nested or disjoint). Complete it to a rooted binary tree of sets by adding the whole set, singletons and binary refinements, identifying duplicate sets. Sample a marked cross $G$ with probabilities given by cross weights.

There is a random strict priority order with $G$ the highest cross satisfying the following requirements at **every** node $S$. Write $a,c$ for the return and cross masses in $S$, and $u=a+c$.

1. Conditional on **each** $G$ outside $S$, the winner in $S$ is sampled proportionally to its weights.
2. Conditional on the **event** $G\in S$, each return $i$ wins with probability $w_i/u$. A cross winner in that event must be $G$.

Conditions of zero probability are omitted. The second condition deliberately averages over the identity of the internal mark.

**Proof.** Generate winners from the leaves up. A parent winner must be a child winner. Work with independent child randomness given the mark. If the mark is outside a parent, choose the child by mass and keep its winner. This proves the first condition inductively.

Suppose now that the mark lies inside the parent. Call the child masses $U,V$, their return fractions $x,y$, and set
$$
C=U(1-x)+V(1-y)>0,\quad p=U(1-x)/C,\quad
h=Ux/(U+V),\quad k=Vy/(U+V).
$$
The marked side is left with probability $p$. Conditional on **which side** is marked, the two return indicators are independent Bernoulli variables of means $x,y$. Indeed the outside child's law is the same at every identity of the other child's mark. Averaging inside that child now gives the induction hypothesis. Under that conditioning each return winner, given its color, is proportional among returns on its side.

When neither child returns, choose the marked winner. When both return, either can be chosen. In the left-return-only cell we must take the left winner if the mark is on the left, and otherwise may take either the left return or the mark. There is a symmetric choice in the right-return-only cell. These rules ensure that whenever a child hides the mark under a return, the parent also selects a return.

Let $\ell=x(1-y)$, $r=y(1-x)$, $z=xy$. The total probabilities $f,g$ allocated to returns from the two single-return cells can be chosen so that
$$
p\ell\le f\le\min(\ell,h),\qquad
(1-p)r\le g\le\min(r,k),\qquad f+g=h+k-z .
$$
Indeed $p\ell\le h$, since
$$
UC-(U+V)U(1-x)(1-y)=U^2(1-x)y+UVx(1-y)\ge0
$$
and the other side is symmetric. The slack over the two lower endpoints is
$$
h+k-z-p\ell-(1-p)r=h+k-px-(1-p)y
=\frac{UV(x-y)^2}{(U+V)C}.
$$
For the upper endpoints use $h+k-z=U\ell/(U+V)+Vr/(U+V)$ and bound each summand by its corresponding upper endpoint. Two intervals therefore suffice. For example take $f=\max(p\ell,h+k-z-\min(r,k))$.

Allocate the free parts of the single-return cells by tossing coins with the indicated masses divided by the available cell masses. The double-return cell splits into $h-f$ and $k-g$. Zero cells require no coin. These decisions use the side and colors only. Thus the total left and right return probabilities are $h,k$, retaining proportionality of labels. This proves condition 2 and completes the induction on winners.

For clarity, these local winners admit **one strict order**. Direct a comparison from each winning leaf to the other child's winner. Merging two trees this way gives an outward tree on the leaves rooted at the final winner. Every ancestor of $G$ in this comparison tree is a return, since each is a winner in a set containing $G$. Put the chain of strict ancestors first in ancestral order, then $G$, then extend the remaining partial order. All prescribed winners survive and $G$ is highest among crosses. This proves the lemma.

## 3. Two branching vertices

Merge parallel channels for the moment. Pick two distinct hubs $A,B$ covering all branching vertices, adding arbitrary hubs if necessary. Following the forced outgoing arcs from any nonhub reaches a first hub, since a forced cycle elsewhere contradicts strong connectivity. This partitions nonhubs into two basins. Each outgoing hub arc has a deterministic continuation up to and including its next hub. The crossing arcs from $A$ to the $B$ basin or directly to $B$ have positive total rate by strong connectivity, as do those in reverse.

Divide **all** rates leaving each hub by the total rate of its crossing arcs. A tail factor multiplies every tree of a particular root by the same constant and preserves $P$. Group the outgoing choices by **destination** hub.

* The $A$ group consists of $A$ returns of weights $a_i$ and $B$-to-$A$ crosses of weights $c_j$ with $\sum c_j=1$.
* The $B$ group consists of $B$ returns and $A$-to-$B$ crosses, with the same normalization for its crosses.

For a nonhub root $r$ in the $A$ basin let $S_r$ consist of choices in the $A$ group whose continuation visits $r$. It is nonempty by reachability, taking the last hub before $r$. These sets are laminar, since after two continuations meet they agree up to their first hub. Do the same on the other side.

Independently apply Section 2 in each group. Assign strictly decreasing real scores along each resulting priority order, translating each group to put the marked cross at score zero. Give forced arcs score zero. At root $A$ the tree chooses just the marked $B$-to-$A$ cross in addition to forced arcs. Its marginal is correct. Likewise at $B$.

For $r$ in the $A$ basin put $S=S_r$, $a=\sum_{i\in S}a_i$, $c=\sum_{j\in S}c_j$, where the two sums use their respective colors. There are precisely two disjoint types of admissible pairs of hub arcs.

* An $A$ return through $r$ and any $B$-to-$A$ cross.
* Any $A$-to-$B$ cross and a $B$-to-$A$ cross through $r$.

Indeed a return missing $r$ on its own side closes a cycle. After following either allowed pair, both hub paths reach $r$, so every nonhub does too. The forced factors are identical within this root. The total remaining product weight is $a+c$. The maximum score for either type is that of its best eligible choice in $S$ plus zero for its free cross. The strict winner in $S$ therefore chooses the type and the other hub takes its appropriate marked cross. This also covers a type being absent.

Each $A$ return in $S$ wins with probability $a_i/(a+c)$ by the two conditions. The free $A$-to-$B$ cross in the second type is independent of that decision. A $B$-to-$A$ cross $j$ outside $S$ is taken with probability $c_j a/(a+c)$, because it must be the mark and the winner must be a return. For $j$ inside $S$, if it is the mark it is always taken. If another cross inside is marked then $j$ cannot be taken. If the mark is outside, $j$ must win in $S$. Its total probability is
$$
c_j+(1-c)\frac{c_j}{a+c}=\frac{(1+a)c_j}{a+c}.
$$
These are exactly the edge marginals of the two product-weighted types. Interchange the hubs for the other basin. Matching individual marginals at each root suffices to reproduce $P$.

Finally draw one channel per parallel bundle proportionally to rate, shared by all roots, maintaining its score and placing the others strictly below it. Each winning family stays exposed and these are the conditional channel marginals under product weights. The sample space of orders and channel choices is finite.

For a case beyond both a two-layer deletion and treewidth two, consider arcs $02,03,04,13,24,35,41,50,51,52$. Only 0 and 5 branch. The sets $\{0\},\{5\},\{2\},\{1,3,4\}$ give a $K_4$ minor. No deletion can leave just one directed layer of arcs, since every remaining vertex would need a missing incoming or outgoing direction, requiring the deleted vertex to have five neighbors. Here the maximum degree is four. Adding arbitrarily many new two-edge returns from 0 via separate forced vertices preserves the two branching tails. The original induced graph still obstructs a two-layer deletion.

For sharpness use [Hu, §2.3](https://doi.org/10.5281/zenodo.25106436). The arcs $01,02,12,13,24,30,34,41$ of rates $(2,1,2,1,1,1,2,1)$ have three branching tails. His linear functional
$$
-X_{1,02}+X_{4,02}+X_{1,34}-X_{0,34}+X_{2,12}-X_{0,12}+X_{2,30}-X_{0,30}
$$
is at most one on all uniquely constructable families and equals $1438/1425$ on $P$. It is unchanged by adding the same row to each root, so the same witness precludes a common centered mixture for all drives. The script repeats this enumeration. This does not refute the single-drive assertion.

## 4. A local obstruction test for a fixed drive

Let $B$ have columns $e_i-e_j$ on arcs $i\to j$, and let $T$ have columns $e_i$. Replace rates by the positive circulation $q_{ij}=\pi_iW_{ij}$ using the unperturbed $\pi$. This preserves all tree laws by tail scaling. With $Q=\operatorname{diag}(q)$ put $L=TQB^\top$. Differentiating stationarity yields
$$
L^\top x=-BQd.
$$
Responses here are classes modulo constants. Conversely the equation determines this class by strong connectivity.

If the fixed-drive hull fails, a zero-sum $y$ strictly separates $x$ above every exposed tree sum. Solve $Lv=y$, possible since the rates are balanced. Fix $v$. On the arcs $E_I$ the stacked matrix
$$
\begin{pmatrix}B\\ T\operatorname{diag}(B^\top v)\end{pmatrix}
$$
has at most $|I\cup N^+(I)|+|I|-2$ independent rows. Delete unused rows. The first block has row sum zero, and the second block has row sum equal to $v^\top B$, giving two independent relations. A violation supplies a nonzero kernel vector $Z$ supported there. Along $q+tZ$ both balance and $Lv=y$ persist. Therefore
$$
y^\top x(t)=-\sum_e (B^\top v)_e(q_e+tZ_e)d_e
$$
is affine. One can reach a first zero without decreasing this objective. For mixed signs choose the improving endpoint. For one sign, change the sign of $Z$ to make it nonnegative. Its circulation decomposes into cycles, so every active component is strongly connected. The second block equation says $v$ is harmonic on each such component, hence constant there by the maximum principle. The objective is constant along this line. At the reached endpoint some flow remains since $y\ne0$.

We recall the boundary argument from ZC §§2–4 to specify exactly which smaller instances suffice. Pin one coordinate of each response at zero. All coordinates stay bounded by $2(n-1)\|d\|_\infty$ by the tree formula. Take a subsequential limit $z$. If the endpoint support is spanning and strong, continuity and the smaller graph's hull suffice, penalizing missing arcs in the exposing scores.

Otherwise choose a positive component on a proper set $U$ with at least two vertices. Restricting the limiting balance equations shows $[z|_U]$ is the internal response there. Contract $U$ in the original graph, retaining exterior channels. For each prelimit circulation the exterior flows are balanced on the quotient. For an internal vector $h$, extend by zero, add $h_i$ to each external drive with tail $i\in U$, solve on the quotient, pull its response back and add the extended vector. This affine construction descends to classes, since a constant shift on $U$ cancels against a shift at the quotient tail. With $h=x(t)|_U$ it gives the original response by summing the equations on $U$.

With $h=z|_U$ the result is in the original hull. Mix first over exposed internal families, then solve the smaller quotient with the drive specific to each family. Expand each quotient tree by the internal tree rooted at the true root if inside, or at the tail of the unique quotient exit otherwise. Exposure follows by additive lexicographic priorities, maximizing first the number of selected internal component arcs, then quotient score, then internal score. At the first maximum there are $|U|-1$ such arcs and no other internal arc. A finite choice allows the priorities to be combined into one score. By the same tree bound the change from $x(t)|_U$ to $z|_U$ has quotient oscillation cost at most $2(|V/U|-1)\|x(t)|_U-z|_U\|_\infty$, in addition to the change in the extension itself. It tends to zero. Closedness contradicts strict separation, proving Lemma 2.

For a six-vertex ten-arc graph a proper spanning support has at most nine arcs, hence cycle rank at most four. All smaller vertex cases have at most five states. Thus the cited ZC results suffice for this application.

## 5. Six-state certificates

By ZC, a least exposed obstruction of size six must have ten arcs in a simple orientation of minimum undirected degree three. The undirected complement has maximum degree two, six vertices and five edges. Its components therefore consist of one path (a singleton allowed) and possibly a cycle. The path sizes are $6,1,2,3$. The verifier orients all edges, tests for a tree at each root and removes isomorphic copies by every automorphism of each skeleton. The four counts, in this order, are $129,24,19,28$.

For each directly certified orientation, set the last outgoing drive at each tail to zero by subtracting a tail constant. This adds the same root-dependent translation on both sides. There are four remaining columns, recorded in sorted arc order. Subtract root zero's row from the other five. Each stored score vector likewise has four entries. The verifier recomputes the unique maximizing tree at every root, producing a $5\times4$ matrix $V_i$ for each such vector. Only a subset of exposed families is needed.

Decompose the balanced circulation into nonnegative multiples of simple directed cycles by successive cycle subtraction. Expand the rooted tree polynomials by choosing one cycle containing each selected arc. Balance gives identical tree partition polynomials at all roots (uniform stationary law), also checked coefficient by coefficient. For a monomial of degree five the verifier obtains the common mass $k>0$ and a matrix $H$ of unnormalized, root-subtracted incidence sums. It suffices to represent $Hd/k$ for every reduced $d$, since the final weights of these representations are the masses times their monomials divided by the common positive partition function.

Put $D_i=H-kV_i$. Each coefficient gets one of two exact tests with positive integer weights.

* Pairs $(i,t_i)$ certify $\sum_i t_iD_i=0$.
* Triples $(i,j,t_{ij})$ certify the identity
$$
\sum_{i,j} t_{ij}\,(b^\top D_i d)(b^\top D_j d)=0
$$
for all $b\in\mathbb R^5,d\in\mathbb R^4$. The verifier expands in commuting variables indexed by an unordered pair of rows and an unordered pair of columns. If $Hd/k$ lay outside the convex hull of $V_i d$, strict separation would give a $b$ with **every** factor positive. The nonempty sum would then be positive, a contradiction. We never infer an identity of the first kind from the second.

The table at the end of [check.py](check.py) uses the deterministic monomial order of first encounter in the nested loops over roots, trees and cycle choices. The program rebuilds all coefficient targets and requires one witness per target. There are 8,470 linear and 36 quadratic certificates on 85 orientations. The subset bound covers 17 orientations including two of those 85, hence 100 in the union. Each question mark in [checks.txt](checks.txt) means this work leaves that type undecided. The finite computation is part of Theorem 3. It is unnecessary for the positive part of Theorem 1 or for Lemma 2.
