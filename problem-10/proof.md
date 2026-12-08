# Sparsest realizations of six terminal cut functions

Denis Titov · Independent researcher · OpenPhysics-Bench, Problem 10

## 1. Statement and normalization

Take a finite undirected graph with seven distinct terminals labelled A, B, C, D, E, F and O. Edges can have arbitrary positive real weights. Delete unused isolated vertices. For a set of terminals $I$, let $h(I)$ be the minimum weight of a cut with precisely those terminals on one specified side. In particular $h(\varnothing)=0$ and $h(I)=h(T\setminus I)$, with $T$ the full terminal set.

In this note the six functions are defined directly by the six graphs in [graphs.json](submission/graphs.json). The original task checker [confirms](check_output.txt) exact agreement, with scale one, with the corresponding six target vectors. The proof below also works without access to the task package. Use `verify.py --targets PATH` to check each coordinate independently against a local copy of the task input.

**Theorem.** In the order 110, 145, 146, 168, 180, 181 the minimum numbers of positive edges are **18, 21, 18, 25, 19, 21**. This applies to all finite undirected realizations with any number of internal vertices and any positive real rescaling of the given function. For each of 110, 145 and 168, exactly two minimizers remain up to internal vertex names with the terminals fixed. They form one class for each target under terminal permutations preserving its cut function.

For 146, 180 and 181 there are respectively 3, 10 and 3 fixed-label classes. Permitting symmetries of the target gives 3, 7 and 3 classes. The [catalogue](minimizers.json) gives one representative per fixed-label class.

Divide capacities by the common scale to work at the stated normalization. Loops can be discarded and parallel edges combined. Neither occurs in an edge minimizer. The upper bounds follow from exhaustive cut enumeration in `universe.functions`. For each of the 63 nonempty terminal sets with O outside, it tries every side assignment of the internal vertices. The project's checker uses a separate integer max-flow computation. It tests the graph witnesses only. The lower bounds and the classification use the additional arguments below.

## 2. Reduction valid for every realization

Write $c(X)$ for the total crossing capacity of a vertex set $X$. Let $C(I)$ be the inclusion-minimal minimum side inducing $I$. This side is unique. For two minimum sides with the same terminals, submodularity makes their intersection and union minimum. The same argument gives $C(I)\subseteq C(J)$ for $I\subseteq J$. For disjoint $I,J$ use

$$c(X)+c(Y)\ge c(X\setminus Y)+c(Y\setminus X).$$

For their minimum sides equality must hold, since the difference sides still induce $I,J$. Minimality makes $C(I)$ and $C(J)$ disjoint.

Contract each $C(\{t\})$ to its terminal. No other terminal lies there, and every chosen $C(I)$ is a union of contraction classes. Contraction can only restrict cuts, and all target minima retain witnesses, so it preserves the entire function. Terminal $t$ now has weighted degree $h(\{t\})$. For every pair the target equals the sum of its singleton values. This rules out terminal-terminal edges, since cutting off such a pair would save twice the edge weight. Every triple attaining the singleton sum also has a terminal-only minimum side. For seven terminals the sets of size at most three determine the full function by complementation.

Call a triple special if its value is below the singleton sum. Pick its minimum side as above. Label each internal vertex by the bits indicating membership in these chosen sides, in lexicographic triple order using ABCDEFO. A label cannot select two disjoint triples. Merge equal labels, dropping loops and combining parallel edges. Special sides survive, as do all the terminal-only witnesses. No new smaller cut can appear. Thus the reduction preserves the vector and never increases the edge count. Include every permissible signature, allowing isolated dummy vertices. There are at most 64 here.

## 3. Forced minimum sides and missing edges

The reduction starts with terminal-only sides for singletons, pairs and ordinary triples. For each special triple include precisely its terminals and all signatures with that bit set. Include also the empty set and the complements. These are tight, meaning $c(X)=h(X\cap T)$. Denote the right-hand side by $b_X$. If $X,Y$ are tight and $b_X+b_Y=b_{X\cap Y}+b_{X\cup Y}$, then

$$c(X)+c(Y)-c(X\cap Y)-c(X\cup Y)
 = 2w(X\setminus Y,Y\setminus X).$$

Both new sides must be tight, and every edge between the two differences must be absent. This inference uses only nonnegative capacities. The implementation `universe.universe` processes through list index 800 or stops sooner when it runs out of pairs. Stopping early is safe because each deletion has a justification and every undeleted pair remains available. Components of the remaining host graph disconnected from all terminals can be dropped. The resulting ordered list of possible edges is $E$.

## 4. Lower bounds by integer combinations of cuts

Let $x_e\ge0$ be the normalized capacity on $e\in E$, with zero for an absent edge. For any side $X$ let $A_X$ be its zero-one incidence row on crossing edges. We have $A_Xx\ge b_X$, with equality for the proved tight sides.

Each entry in [certificates](certificates) records integer multipliers $y_X$ and a positive integer denominator $d$. Negative multipliers are allowed only on proved equalities. The verifier forms

$$L=\sum_X y_X A_X,\qquad z=\sum_X y_X b_X.$$

Consequently $Lx\ge z$. There are two types of certificates.

1. For each $e$, an upper bound $U_e$ on its capacity is checked by $L_e\le-d$, $L_f\le0$ for all other $f$, and $z\ge-d U_e$. These imply $-d x_e\ge Lx\ge -d U_e$. A zero cap deletes that edge.
2. In the last combination, $L_e U_e\le d$ for every edge and $z=dK$ for the witness length $K$. Every positive edge contributes at most $d$, including when its coefficient is negative. Thus $dK\le Lx\le d\,|\operatorname{supp} x|$.

This proves the edge lower bounds without integrality assumptions on the unknown graph. The LP solver helped find the inequalities. The verification uses only integer additions, products and comparisons. It does not rely on solver feasibility tolerances, an optimality flag, or the completeness of cut separation.

The JSON files contain `caps` indexed by the host edges, `cuts` as decimal integers representing bit sets, and `proofs` in the same order followed by the final combination. Each proof is `[denominator, [[cut_index, multiplier], ...]]`. The first seven low bits of a cut are the terminals in the stated order, followed by admissible signatures in increasing numerical order. Edge order is lexicographic in the resulting vertex indices. The verifier recomputes these lists.

## 5. Exhausting equality cases

Suppose an original graph has exactly $K$ edges. Both contractions must preserve the edge count. A minimum singleton side cannot contain extra nonisolated vertices in this case. Each component of its induced subgraph missing the terminal could be removed from the side, lowering the cut if it had a positive boundary, or contradicting inclusion-minimality otherwise. Hence additional vertices would force an internal edge to disappear during contraction.

Each positive edge of the quotient must contribute precisely $d$ to the final combination. It follows that $L_e U_e=d$ and $x_e=U_e$ for each edge present. Every positively weighted cut in that final combination must be tight. In addition, if the cap certificate for a selected edge $e$ has a strictly negative coefficient on another edge $f$, then $f$ must be absent. Otherwise $Lx$ in the cap argument would be strictly smaller than $-dU_e$.

`classify.py` searches this binary problem exactly. It uses the first 350 proved tight sides (or all if fewer), the required tight sides from the last combination, and exclusions from the cap proofs. It subtracts nested equalities to shorten the search. In any remaining equality, write $a$ for its unmet demand and $b$ for the sum of all unassigned capacities in it. A branch is impossible unless $0\le a\le b$. An edge heavier than $a$ is forbidden, and one heavier than $b-a$ is forced. Otherwise both assignments of a chosen bit are explored. Every retained graph is checked against every cut by exhaustive placement.

No internal vertex of an edge minimizer has degree one or two. A leaf is removable, and a degree-two vertex can be suppressed by putting the smaller incident weight between the two neighbors. For any fixed placement of the neighbors this has exactly the cost obtained by minimizing over the removed vertex. Parallel edges can then be combined. The search drops such candidates and ignores isolated vertices.

It remains to exclude lossless splits of a signature. A minimum original graph cannot lose any edges or merge parallel edges on taking its quotient. Thus a nontrivial split would partition the incident edges into parts each of size at least three. If a multiple split were valid, any intermediate binary split on the way back to the quotient would be valid too, by monotonicity of each cut minimum under merging. The program tests every such binary split up to complement, including all internal vertices of degree at least six. None preserves the function in these cases.

For isomorphism with fixed terminals, order the internal vertices by their seven terminal incidences and minimize the full weighted adjacency string over permutations within equal groups. Finally try every terminal permutation preserving all 128 values of $h$, including permutations involving O. The outputs in [classification.txt](classification.txt) distinguish fixed labels from these larger orbits. The labels on the graphs supplied to the official checker are fixed throughout.

Run `python3 -B verify.py` and `python3 -B classify.py` under Python 3.10 or newer. The second command rechecks the lower certificates before classifying. The problem-specific input and search history are described in [report.md](report.md).
