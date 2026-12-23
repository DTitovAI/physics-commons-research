# PC-90318 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T10:16:20Z · plan. Reviewed the public task and prior results. Recorded the target, tests and stopping criteria. The joint planning file was omitted.
- 2026-12-23T10:22:07Z · local. At a vertex use the graph on neighbours joining pairs of codegree greater than two. A minimal edge is an isolated label. In a square about such an edge, propagate each support avoiding the label to its image on the opposite star by the constant bit. Apply the same at the inverse edge to show equality. Test whether the transported minimal labels give a cube covering on just their components, extending Majid Prop. 4.5 and the one-edge calculation in the supplement to #3002.
- 2026-12-23T10:23:17Z · recut. If all nonzero codegrees are 2 or 4, four-supports cluster in five-pencils by the degree-eight paper argument. For any nonadjacent x,c, a row block of their incidence either contains all five (rows saturated), or is a finite linear space with equally many points and lines. If it contains a two-line it cannot have two four-lines, so different five-pencils meeting in one point must have all cross pairs thick. Investigate a global exclusion by transporting these classes.
- 2026-12-23T10:23:39Z · parity. Odd local cliques suffice. Count at each vertex unordered transversals picking one label per clique. Transport along a selected edge keeps its inverse and permutes all selected labels from the other cliques. A light pair maps to a light pair outside the moving clique by bit-test propagation and the converse. Thus pointed transversals fall into cube-covered components of even order, even under permutations of equally sized cliques. Local clique sizes are 1 modulo 4 when codegrees are at most 4.
- 2026-12-23T10:24:00Z · clique. All triples of mutually light labels give three two-element columns in the incidence cut for the opposite vertex c. Their binary sum is zero, so odd-block rank forces the block to have size three. Hence cliques of light pairs transport without any codegree cutoff. Use the parity of all nonempty light-clique counts, and the product formula in the capped case.
- 2026-12-23T10:24:58Z · propagation. It is enough that codeg(x,b)<=4 for one x and all b != x. In any recut C(x,c) a component with two columns in the same five-pencil is saturated: all five forced, no further column can hit all five. Otherwise rows and columns are linear with every pair incident exactly once. A column missing a point has size equal to its degree. Thus each row weight <=4. Handle x~c by the one or three occurrences of a local pair.
- 2026-12-23T10:29:10Z · derivation. Derived transport on all selected cliques and the one-vertex cap. The 2-column obstructs two incident 4-columns through a point outside it. Keep the general clique law separate from the capped case.
- 2026-12-23T10:29:10Z · specification. Graph tests with all edge orientations and coincident vertices. Target is global odd order outside cycles. No restriction on triangles. Catalogue text omitted. See the linked problem.
- 2026-12-23T10:30:51Z · diagnostics. Checked direct pair and oriented bit tests, state components, light-clique counts, cap propagation and minimal labels. First C5 control reported the bit violation before inspecting all codegrees. Separated the two passes so a failed pair test is reported first.
- 2026-12-23T10:34:44Z · proof. Final proof with individual statements for the per-vertex bound, the edge obstruction and clique parity. Case distinctions do not require independent neighborhoods.
- 2026-12-23T10:34:45Z · review. Reviewed coincidences, reverse propagation, row and column intersections, and earlier degree and order results. The order threshold remains unchanged.
- 2026-12-23T10:34:46Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, flat co-Eulerian graphs, the Majid paper, codegree and flat quantum Levi-Civita connections. The proposal contains a degree-eight supplement. The cumulative order bounds and the local assumptions in earlier papers were compared separately. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked the special columns of two-step transport, reverse propagation, the cut with one two-element and two four-element columns, and the distinction between ordered and unordered labels.

Final reproduction in this folder used Python 3.9.6 with its standard library for the main check.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Checked the two tests directly on 12 even-order graphs, enumerated the selected states and their components, and used two failing controls.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
