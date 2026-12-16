# Enumeration and audit of the surface obstruction

[Theorem and notation](proof.md) · [Search](search.cpp) · [Reproduction](check.py) · [Map audit](audit.py)

## Geometry being excluded

Suppose a map satisfies the hypotheses, is a Klein bottle, and violates the weight bound. Sections 3–5 give pairwise crossing of the faces, incomparable raw vertex labels of size at least two, pairwise coverage on each face shore, and the quartet condition with one replacement. These are the only properties of the inequality used in the enumeration. In particular no variable for the isolated split or a contraction is needed.

A face has length $2k_f\ge4$. Its shores each have size at least three because they strictly contain a raw label. Thus each raw label contains at most $K-4$ terminals. A vertex has degree at least three. Indeed two faces cannot share two edges at a vertex. For a fixed face pair the two possible diagonals have disjoint endpoint sets, as all four quadrants are nonempty, mutually disjoint and distinct up to complements. Duplicating one diagonal violates simplicity of a face boundary. Euler characteristic zero gives

$$
 E=F+V,\qquad F\le V\le 2F,\qquad E\le3F.
$$

This justifies the storage limits. The program checks $F\le26$ for distinct left terms. If an input uses repeated copies, their number is at least $F$.

## Seeds

Terminal sets are bit masks. Store faces by the smaller integer of the two complementary masks. Store vertex sets in their raw orientation. There are two passes.

* **At least one square.** Select a square of minimum value $100m+s$, where $m$ is its smaller shore size and $s$ the sum of the sizes of its four raw labels. Here $s<100$. Put the smaller shore first. On a shore of size $r$, the two labels cover it. Their omissions are disjoint nonempty sets, so up to terminal permutations they are specified by sizes $1\le a\le b$, $a+b\le r$. The square symmetries permit ordering each of the two opposite pairs independently. The loops in the square pass enumerate all such seeds. Ties and invalid seeds are harmless. Later squares of strictly smaller score are forbidden.
* **No square.** The equalities above and $2E\ge6F$ force all faces to be hexagons and all vertices trivalent. At one vertex with raw label $R$, the three incident shores are $R\cup X_i$ with the $X_i$ nonempty and pairwise disjoint. Indeed each pair is consecutive and the intersection is exactly $R$. Their three sizes may be sorted by a symmetry of the link. The loop reserves an arbitrary remaining block. Opposite endpoints are the complements of the respective two-shore unions. All legal seeds occur up to permutation.

## Extension

For an edge of a face $A\mid B$ with endpoints $U\subsetneq A$ and $W\subsetneq B$, the other incident face is forced by the quadrant rule. Its shores are

$$
 U\cup(B\setminus W),\qquad W\cup(A\setminus U).
$$

Thus at an open corner consisting of a face and an incident vertex there is a finite list of options. Enumerate each nonempty proper subset of the opposite shore as the other endpoint. Each new edge consumes one place at each of its four incident corners. Each corner has two places. A face cycle or a vertex link that has closed must contain all its current mandatory incidences, and no further incidence with it is allowed.

Choose any corner carrying exactly one edge, preferring the one with the fewest options. A symmetry reduction is local to the current state. Partition terminals by their membership words in all current labels. Permutations within a block fix every current set and edge, hence also all conditions of the problem. It suffices to take an initial segment of each block in a new endpoint. The other face follows by the forced formula. At corners with zero edges this reduction is **not** used when counting possible edges. Two distinct options are needed there.

Every legal completion extends such a branch up to relabeling. Once no one-edge corner is left, any edge adjacent to a visited edge along a face boundary or vertex link has already been visited. The single-cycle conditions and connectedness propagate this to the whole map. We then check all links and boundaries, face adjacency, Euler characteristic, and the quartet condition. No demand is made that other legal cycle choices agree. Finding a single nonorientable survivor would already defeat this purely combinatorial exclusion.

## Safe rejection tests

1. Vertex membership in a face fixes its orientation there. Any split demanding the opposite orientation or equality is forbidden. New face cuts must cross previous ones and new raw labels must be incomparable and distinct up to complement. Two current vertex labels cannot both be inside a future shore strictly larger than their union. For a current incidence $U\subsetneq A$, every other vertex in $A$ must contain $A\setminus U$.
2. Count mandatory vertices on each shore. Each shore must be able to reach the larger count and at least two, using vertices still available. If the smaller shore size would put a square strictly below the seed score, the target is at least three. In the all-hexagon pass no side or vertex link can exceed three incidences on a side or three faces at a vertex, respectively.
3. Let $X$ sum lower bounds on $k_f-2$ over existing faces, using the larger of the two current shore counts and two. Let $Y$ sum lower bounds on $\deg(v)-2$ over the $v_0$ existing vertices, using the larger of the forced incidence count and three. Then $X\le V-F$, $Y\le 2F-(V-v_0)$, since each future vertex contributes at least one. Thus $X\le26$, $Y\le52$ and $X+Y-v_0\le26$ are necessary.
4. The live mask contains all four-sets meeting every current raw label. For each current vertex and each of its terminals a live quartet must hit that vertex only there. At the stronger test each outside terminal must occur in a live quartet differing by one exchange from the chosen quartet. A quartet failing this stronger condition stays eligible as a replacement. Adding further vertices only shrinks the live set, so failure is permanent. The stronger test is delayed for short prefixes and always run on completed maps.

Each full pass starts from all seeds. The optional parallel split numbers visits at exactly nine edges in deterministic order. A job takes one residue class. Since the edge count increases by one at each step and each seed starts below nine, this partitions the deeper nodes. Shorter prefixes are counted only in job zero. No output from another branch is used to make decisions.

## Two orientation checks

The grower chooses an arbitrary direction around each face. Each shared edge imposes a sign relation between the two face directions so that they disagree along the edge. Consistency is orientability.

Each line of [maps.txt](maps.txt) has $K$, the orientation bit (one means orientable), the edge count and four integers per edge giving the two face masks and two raw endpoint masks. [audit.py](audit.py) reconstructs the sets with Python sets, checks the incidence and quadrant rules, both kinds of cycles, connectedness, the Euler count, and the quartet property by trying substitutions directly. It tests bipartiteness of the triangle adjacency graph in the barycentric subdivision. A triangle is a flag consisting of one incident vertex, edge and face. Ordering its corners by cell dimension induces the same order on a common side in the two neighboring triangles. Their signs must therefore alternate. This is an independent check of orientation on the emitted maps. Completeness rests on the preceding growth argument and the implementation of the search.

The [control](klein-control.txt) is a nonorientable surface of Euler characteristic zero obtained by omitting the replacement step. It satisfies the weaker four-set hitting tests. The auditor detects its failed replacement and rejects an intentionally reversed orientation claim. It is a geometry control only.
