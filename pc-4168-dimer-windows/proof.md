# Connecting dimer configurations by clearing a window at one end

Denis Titov · Independent researcher

## Result

For the following seven choices of $D=[a]\times[b]$, every two tilings of $D\times[N]$ of even volume communicate by square flips and cube trits, for **every length** $N\ge 2$.

| $a\times b$ | window $w$ | exits at $w$ | largest number of nodes at any one depth through $w$ |
|---|---:|---:|---:|
|3 × 3|4|126|1,173|
|3 × 4|5|924|19,779|
|3 × 5|5|6,435|300,811|
|4 × 4|5|12,870|830,562|
|3 × 6|6|48,620|5,145,094|
|4 × 5|6|184,756|35,904,353|
|3 × 7|6|352,716|81,804,242|

The diameter is $O_D(N)$. With rate one per available move, the continuous-time chain has relaxation time $O_D(N^2)$. See [the path count](mixing.md). Side lengths may be permuted. The constants can be large. The proof of the finite part uses exhaustive enumeration with integer operations.

This addresses the box conjecture stated as [Conjecture 1 in Local dimer dynamics in higher dimensions](https://arxiv.org/pdf/2304.10930). That paper describes prior results for two floors, refinement and reserved space, and proves local movability. The [domino group paper](https://arxiv.org/abs/1912.12102) develops the plug and floor point of view. [Saldanha, especially the discussion on pp. 23–24](https://arxiv.org/pdf/2007.09500), discusses giant components and the remaining connectivity question. Here we include all exceptional tilings as well as typical ones in the seven families. We use the original box, without any extra floors. For background on flips, trits and twist see [Milet and Saldanha](https://arxiv.org/abs/1410.7693). The universal assertion over unbounded cross sections remains open in this work.

## 1. What to check

For a cross section $D$ with its grid edges, a prefix of height $t$ and exit $Q\subseteq D$ is a matching covering everything except exactly the specified vertices $Q$ in its top layer. They are reserved for edges into the next layer. At height zero only the empty exit exists. All paths of moves in such a prefix fix its exit and use no outside vertex. We use only the following moves.

* Flip two opposite edges of a unit square onto its other two edges.
* In a unit cube delete two opposite vertices. Exchange the two matchings of the resulting six-cycle, leaving everything else fixed. This is a trit.

Both are allowed in [PC-4168](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4168). Exhibiting paths with this subset suffices.

**Finite criterion.** Suppose $w\ge 2$ satisfies all three conditions.

1. At heights $1,\ldots,w-1$ the empty exit has at most one component.
2. For every exit at height $w$ there is exactly one component.
3. Each exit attainable at height $w$ is attainable at height $w-2$.

Then every closed box on this section is connected whenever it has any tiling. Moreover, at heights $w+2k$ for any $k\ge0$ all fillings with the same exit communicate.

**Proof.** Take the bottom $w$ floors of any filling of height at least $w$. Their outgoing edges specify an exit $Q$. With that same exit, there is a filling consisting of two bottom floors paired vertically, then $w-2$ floors realizing $Q$. By the second condition we can reach it in the window. The crossing edges and the upper part are untouched. Now delete the paired floors. This preserves the exit of the original filling, including when the original height was exactly $w$.

Apply this operation to both fillings. A path after shortening lifts by restoring the identical pair at the bottom. For a closed box, stop below $w$ and use the first condition. At height zero the empty filling is unique. For arbitrary common exits starting at height $w+2k$ stop at $w$. The maximum path cost in any of the finitely many window graphs or smaller connected closed boxes is a constant depending only on $D,w$. Shortening gives the asserted linear bound. This argument also shows that every exit attainable at any height congruent to $w$ modulo two is attainable at $w$, by shortening or padding at the bottom.

## 2. Finite computation

The table is proved by [window.cpp](window.cpp) with output [windows.txt](windows.txt). The following specifies the recurrence including which histories are kept. It is important to count separate classes at a given exit even when all complete boxes checked so far are connected.

Let $C_t(P)$ be the set of components of prefixes ending at $P$. At level zero use the one empty prefix. A node at level $t$ consists of

* a class $c\in C_{t-1}(P)$, with $P$ determined by $c$,
* any matching $H$ on the induced graph $D\setminus P$, including the empty matching.

Its exit is $Q=D\setminus(P\cup V(H))$. Append to a representative of $c$ one layer with incoming verticals from $P$ and floor edges $H$. All fillings represented by the node are mutually connected since the old moves fix the old exits. Every filling appears.

Within a layer, join nodes differing by a square flip of $H$. For moves across the last interface the previous step supplied relations on the old classes. Each relation records a pair of representatives with identical earlier floors and identical incoming edges to the last old floor.

* $V_e(c,d)$ for $e=uv$ means that this old floor has $e$ in $c$, and deleting it gives a representative of $d$ with exits $P\cup\{u,v\}$.
* Let $x,w$ be opposite corners of a floor square and $y,z$ its other two corners, in either order. $T_{xwy}(c,d)$ means that $x$ is an exit of $c$ and the old floor has edge $wy$. Replacing it by $xy$ gives a representative of $d$ with $x$ replaced by $w$ in the exit.

At level zero both relations are empty. For $e\in H$ and each $V_e(c,d)$, join $(c,H)$ to $(d,H\setminus\{e\})$. This inserts the two vertical dimers of a square flip. For $wz\in H$ and $T_{xwy}(c,d)$, join to $(d,H-wz+xz)$. The trit changes the one vertical at $x$ to one at $w$. The omitted cube corners are the old-layer $z$ and new-layer $y$. All joins preserve $Q$. We may use undirected edges, so one direction of a flip suffices.

Take connected components of this node graph separately at each exit. To emit the next relations, scan all nodes again. Holding the old class fixed, delete each possible floor edge or pivot one of its ends to an exit as in the definitions. Look up the two resulting class numbers and store their pair. This step records availability of a change of exit, **not** a union across exits. Both representatives can be taken with the very same previous filling. Conversely any such pair is encountered in this scan. This proves the induction for the relations. A move wholly in the older prefix, in the last layer, or through their interface exhausts the possibilities for our two move types. Thus the computed components are the desired classes.

## 3. Implementation and checks

In `window.cpp` the vertex set, the exit and the edge set of a floor matching are bit masks. The edges are grouped at their lesser endpoint. On a remaining set $S$ choose the least vertex $v$, first leave it unmatched, then try each still available neighbour $u$. The number of completions is

$$
 F(S)=F(S-\{v\})+\sum_{u\sim v,\ u\in S} F(S-\{u,v\}),\qquad F(\varnothing)=1.
$$

`enumerate` follows that order. `rank` skips whole subtrees using $F$. A remaining empty matching has rank zero. Adding the offset of the previous class gives the node index. The union-find forest records node connectivity. Class numbers are local to one exit, so a relation stores a bit set of destination numbers for an exit uniquely determined by its operation. The computation checks the class capacity and integer bounds with assertions. All tested stages have at most four classes per exit. The vertex and edge masks have room for the full graphs in the table. The bounds for the small group sizes are checked before using them in shifts. No hashing or probabilistic equality test determines a merge.

The field `empty` counts classes with empty exit. At odd volume there are none. `max` is the maximum multiplicity over exits. `new_vs_depth_minus_two` counts masks presently attainable and absent two steps earlier, starting at depth three. Earlier printed zeros in that field are placeholders. A certificate requires the latter two fields to equal one and zero respectively, with the small closed heights checked along the way. For example, at $3\times 6$ depth four the maximum is one but 1,308 masks are new relative to depth two. Merely stopping at maximum one would not verify the criterion.

[check.py](check.py) additionally enumerates actual whole matchings for small dimensions and computes components using chordless cycles from the grid graph. For $3\times3$ at heights one, two and three it finds respectively 99, 127 and 126 components across 98, 126 and 126 attainable exits. At height two the 229 closed tilings form three components with only squares and one when six-cycles are added. At height four the 117,805 closed tilings are connected. These are regression checks. The table uses the full recurrence.

[Peel.lean](Peel.lean) checks the induction in height given the indicated shortening and gluing implications. Establishing those implications geometrically and validating the program are written and computational parts of this proof. The full benchmark statement has not been formalized.
