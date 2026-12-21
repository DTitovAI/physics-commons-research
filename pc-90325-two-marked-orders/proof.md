# One law for all drives in networks with distribution, local returns and merging exits

Denis Titov · Independent researcher · [Physics Commons PC-90325](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90325)

## 1. Graphs and result

A tree into $r$ uses one outgoing arc at every vertex other than $r$ and leads every vertex to $r$. Write $P_{re}$ for the probability of arc $e$ in this tree under weights proportional to products of rates. A family picks one tree at every root. It is exposed if one additive score on arcs makes each pick strictly best at its root. Such a family is uniquely constructable, since any different family has strictly smaller total score and hence different total arc counts.

Use the following class of directed graphs. All indicated rates are arbitrary positive numbers. All paths described as forced consist of vertices with one outgoing arc after the initial choice. Empty intermediate paths are allowed.

1. A vertex $o$ has one arc to a distributor $a$. The other outgoing arcs of $o$ are direct inputs. Every outgoing arc of $a$ is a distinguished input. There is at least one distinguished input.
2. Each input leads to one station $b_i$. Each station receives at least one input. It has a single exit and may also have any number of return arcs that lead back to it along forced paths. There is at most **one distinguished input per station**. Neither the number of stations nor the number of direct inputs nor the number of returns is bounded.
3. For each station its inputs and returns may merge in any pattern on the way to that station. After two paths meet, they coincide up to the station. The intermediate vertices of these incoming paths are private to that station as a group.
4. The station exits proceed toward $o$ through a separate network of forced paths. They may merge in any pattern. There are no other vertices or arcs, no loops and no intermediate vertices shared between the input and exit networks. The vertices $o,a,b_i$ are distinct.

Thus the incoming paths at each station and the outgoing paths of stations have two separate laminar structures. A collection of sets is laminar if two members are disjoint or one contains the other. Strong connectivity follows by following exits to $o$ and using all the input and return options.

**Theorem.** At every assignment of rates on every such graph, a *single distribution independent of the perturbation* on exposed families reproduces all the entries of $P$. In particular, the fixed-drive question holds here. The theorem says nothing about all directed graphs.

Indeed, if $M$ is the incidence matrix of a random family and $d$ is the vector of log-rate slopes, the directed matrix-tree formula followed by logarithmic differentiation gives
$$
 x=(I-\mathbf 1\pi^\top)P d=\mathbb E[(I-\mathbf 1\pi^\top)M d].
$$
Here $\pi$ is the normalized stationary law. The first equality follows by differentiating the sum of products at each root and subtracting the derivative of the common log normalizer.

## 2. Two consequences of a marked order

Use the marked-choice lemma of [my earlier submission #3137, §2](https://github.com/DTitovAI/physics-commons-research/blob/7b9daf5e5d64cbddb7112965a2eeb4ff589de1f4/pc-90325-marked-orders/proof.md). For clarity, call the two colors **primary** and **ordinary**. The primary weights sum to one. Given any laminar collection, there is a random strict order on the leaves with highest primary $G$ sampled according to primary weights. At a node $S$ of ordinary mass $h$ and primary mass $c$, $h+c>0$, write $W_S$ for the highest leaf there.

- Given any particular $G$ outside $S$, the winner is sampled proportionally to weights in $S$.
- Given the event $G\in S$, any ordinary leaf $e\in S$ wins with probability $w_e/(h+c)$. A primary winner then equals $G$.

Ignore zero-probability conditioning. A short derivation is included in the appendix.

First, **if a node contains at most one primary, its winner is independent of the global mark** and has the proportional law. Inside the node there is at most one possible value of the mark, and the missing primary probability is obtained by subtraction.

Second, **replace an ordinary winner by the global mark** to obtain an effective primary $J_S$. The unconditional chance of each ordinary win is $w_e/(h+c)$. A primary wins with total probability $c/(h+c)$. For any primary $j$,
$$
 \Pr(J_S=j)=\frac{h w_j+\mathbf 1_{j\in S}w_j}{h+c}.               \tag{1}
$$
For $j$ outside $S$, it must be marked and an ordinary leaf must win. For $j$ inside, all outcomes with $G=j$ count, plus the cases where the mark is outside and $j$ wins. This gives $w_j+(1-c)w_j/(h+c)$. Formula (1) is a marginal statement. It does not assume independent winners across nodes.

## 3. The two orders and their scores

Write $A$ for the sum of rates leaving $a$. Give each distinguished input $e$ effective weight $l_e=W_{oa}W_e/A$ and each direct input $l_e=W_e$. Let $L_i$ be the total effective input weight at $b_i$. In the **upper order** take the distinguished inputs as primary, divide all effective weights by $W_{oa}$, and include the station blocks $S_i$ of all their inputs and every union of blocks whose exits pass through one given forced exit vertex. These sets are laminar. Let $G$ be the global mark, $M_i$ the best input in $S_i$. By the first consequence above,
$$
 \Pr(M_i=e\mid G)=l_e/L_i
$$
at every possible value of $G$.

In the **lower order** at $b_i$, all its inputs are primary, of weights $l_e/L_i$. Its returns $f$ are ordinary, with weights $W_f/E_i$, where $E_i$ is its exit rate. Include the sets of leaves going through each forced incoming vertex. Use the marked order conditionally on having $M_i$ as its mark, with fresh randomness given that mark. This is a valid disintegration on a finite space. The resulting lower order at each individual station is independent of $G$, because its conditional distribution depends only on $M_i$, which is independent of $G$. No joint independence among the $M_i$ is needed.

Here is the compatibility argument. Start with distinct numerical priorities on inputs realizing the upper order. In each block keep the value of its top input and the value of its distinguished input if present. These one or two anchors occur in the same relative order in the lower order, since $M_i$ is its highest input. Fit the whole lower order, including the return leaves, around the anchors by strict interpolation, choosing real values in the intervening or exterior intervals. Write $t_e$ for the resulting values. Every block still has its old maximum and all distinguished priorities are unchanged. Thus all upper block-union winners and the highest distinguished input are preserved. No other upper comparisons are needed.

Give forced arcs and station exits score zero. Put $t_* = t_G$. Score $oa$ by $t_*$, a direct input by $t_e$, a distinguished input by $t_e-t_*$ and a return $f$ at $b_i$ by $t_f-t_{M_i}$. A free distributor chooses $G$ at score zero. Routing via the distributor to a specified input or taking a direct input with a free distributor therefore has the same score rule, namely $t_e$.

## 4. Root checks

Every forced arc has a deterministic marginal at each root. A station away from the root's own incoming paths must exit when it has an outgoing choice, since its returns would form cycles. In the product calculations below remove the common forced factors and the exits common to the alternatives.

**Root $o$ or $a$.** At $o$ the distributor is free and uses $G$, of law $W_e/A$. At $a$ the arc $oa$ is required and the distributor has no outgoing arc. All stations exit.

**Root on the exit network, or a station itself.** Let $S$ be the union of input blocks leading to it, a single block for a station root. To reach this root, $o$ must take either a direct input in $S$ with a free distributor, or $oa$ with a distinguished input in $S$. Otherwise the walk returns to $o$. The winner is the upper winner on $S$. After factoring out $A$, the two types have weights $l_e$. Each direct input in $S$ has the right marginal, as does $oa$ by subtraction. For the outgoing arc of $a$, the actual selection is the effective primary of (1), which has exactly the desired mixture of a free and a restricted distributor. At a station root omit that station's exit in both calculations.

**Root on a forced incoming path at $b_i$.** Let $S$ be the local set of input and return leaves passing through that root. There are precisely two types.

- $b_i$ exits. An input in $S$ must be taken.
- $b_i$ takes a return in $S$. Any input leading to $b_i$ may be taken, including one already passing through the root.

In either case an input to a different station would return to $o$ and is forbidden. Factoring out $A E_i L_i$ gives respectively total masses $c$ and $h$ in the lower normalization. In the second type the unrestricted input has law $l_e/L_i$. With the assigned scores the best second-type score for return $f$ is $t_f-t_{M_i}+t_{M_i}=t_f$. Thus the strict lower winner decides the type. Each return has the correct marginal and the exit follows by subtraction. The input actually used has exactly (1) for the lower order, which is the required product-weighted marginal. When it is distinguished the distributor must take it. When it is direct the distributor uses $G$ independently of the entire local decision, with its required free law. This checks the marginals of every outgoing arc of $o$ and $a$.

Each root has a unique maximizing tree. The scores work simultaneously at all roots, which finishes the proof.

## 5. Why separate cycle coefficients can fail

Take the seven-state graph with arc list
$$
 02,\ 10,\ 13,\ 25,\ 34,\ 46,\ 50,\ 54,\ 61,\ 62,\ 63,\ 65
$$
in tail-first notation. Set $o=6$, $a=1$, $b_1=5$, $b_2=3$. The return $50$ shares the path $0\to2\to5$ with the input $10$. Both exits merge at $4$. This is an instance of the theorem.

Consider the sufficient cycle-monomial test of [#3137, §5](https://github.com/OpenRSI-Foundation/physics-commons/issues/3137). Row scaling by $\pi_i$ preserves tree laws. The scaled rates are a circulation, expressible as nonnegative sums of simple cycles by subtracting cycles of positive support. Introduce variables on the cycles in order
$$
 0250,\quad0254610,\quad13461,\quad25462,\quad3463,\quad4654.
$$
Expand each tree's product, using one containing cycle for every arc. The common partition coefficient at a given exponent vector is $m$ for each root by balance, also checked directly. Let $H$ be the matrix of sums of arc indicators over that coefficient, with multiplicity. Use only the columns $(10,50,61,62,63)$, taking all other drive entries zero. The test of representing each $Hd/m$ separately, even up to constants, fails.

| Exponents | $d$ | zero-sum root weights $b$ in order 0 through 6 | $m$ | $b^\top Hd$ | $\min_\alpha b^\top M^\alpha d$ |
|---|---|---|---:|---:|---:|
| 111210 | $(-9,-13,-3,-1,3)$ | $(10,13,-10,-39,39,26,-39)$ | 6 | −2125 | −351 |
| 121110 | $(8,9,5,3,-3)$ | $(-9,1,9,61,-20,-21,-21)$ | 11 | −4322 | −391 |

The [integer enumeration](check.py) takes the minimum over **all** 59 unique families among 11520 families, identified by counting full arc signatures. The scaled gaps are 19 and 21. These are obstructions to that coefficient test only. Actual positive rates combine coefficients and admit the common law above.

The class also has unboundedly many branching vertices. For $m\ge2$ use $oa$, $go$ and in each of $m$ separate branches the arcs $a\to x_i$, $o\to y_i$, $o\to b_i$, $x_i\to y_i$, $y_i\to b_i$, $b_i\to x_i$, $b_i\to g$. All $b_i$ branch. With $3+3m$ vertices and $2+7m$ arcs the cycle rank is $4m$. The disjoint triangles require vertex cover at least $2m$. The graph is an orientation with minimum undirected degree at least three. Deleting one vertex always leaves a directed two-step walk. Contracting $oa$ in the underlying graph exhibits a $K_4$ minor using one branch.

## Appendix. The marked order

Here is a reproduction of the construction in #3137, §2 in the notation of this proof. Refine the laminar family to a binary tree of sets and draw the mark from the primary weights. Given the mark, sample child winner records independently. At a node not containing the mark take a child proportionally to total mass and keep its winner. At a node containing the mark let the child masses be $U,V$ with ordinary fractions $x,y$. Conditional on which side is marked, ordinary-winner indicators in the two children are independent with means $x,y$ by induction. The outside child's law does not depend on the particular mark. In each child an ordinary winner, conditional on that color and the marked side, is proportional among ordinary leaves.

Set $C=U(1-x)+V(1-y)>0$, $p=U(1-x)/C$, $h=Ux/(U+V)$, $k=Vy/(U+V)$. If neither child winner is ordinary, keep the mark. When both are ordinary one may choose either. With just one ordinary winner it must be kept if its side contains the mark. Otherwise either it or the mark is allowed. Put $\ell=x(1-y)$, $r=(1-x)y$, $z=xy$. The total probabilities $f,g$ of keeping the sole ordinary winner on the left or right must satisfy
$$
 p\ell\le f\le\min(\ell,h),\quad (1-p)r\le g\le\min(r,k),\quad f+g=h+k-z.
$$
For the first interval $p\ell\le h$ follows from $UC-(U+V)U(1-x)(1-y)=U^2(1-x)y+UVx(1-y)\ge0$, and the other is symmetric. The slack over the lower endpoints is $UV(x-y)^2/((U+V)C)$. The sum required is $(U\ell+Vr)/(U+V)$, whose two summands are bounded by the respective upper endpoints. Choose $f,g$ in these intervals, randomizing only in the flexible cells, and split the double-ordinary cell in masses $h-f,k-g$. The two stated properties follow by induction.

Finally, draw a comparison from each chosen winner to the other child winner. These form a rooted tree directed outwards. Every strict ancestor of the mark is ordinary, since a primary winner on a node containing the mark must be the mark. List the ancestors in order, then the mark, then extend the remaining precedence constraints. This supplies the strict order claimed.
