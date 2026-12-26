# Internal adversarial checks for PC-8392

The quantifiers are all cyclic quadrilaterals in the specified half-turn construction and all nonsingular simple periodic rays. No arithmetic restriction on angles, center position, cylinder width or chord endpoints elsewhere in the tiling is used.

## Can the gap lemma discard cycles?

Independently consider the edge equations for vertex values and one unknown increment per label. After choosing a spanning tree, all vertex values are determined by the root and the increments. Each extra equation reduces to the signed label sum around the corresponding fundamental cycle. These rows vanish by balance. Alternatively, first subtract consecutive equations of each label, keeping its first equation. The retained equations solve for the increments once vertex values are given. In row-difference variables the subtracted equations form the incidence constraints of the gap graph, including any isolated variables. Thus the two counts agree even for matchings of size one or a singleton row. The earlier and later inclusions preserve flow conservation at every vertex since distinct gaps in one row have different earlier endpoints and different later endpoints. Equality of cycle dimensions forces both maps to be surjective. A cycle using the last possible rank would have no earlier-endpoint lift.

Both hypotheses matter. A square with four distinct labels has singleton blocks but its cycle is unbalanced. A hexagon with consecutive edge labels 1,2,3,1,2,3 balances. With the three even vertices there are three different pairs required as blocks, only two of which can be consecutive. The block assumption excludes it. A finite component cut out artificially in a box could lose the block property.

## Can geometry evade the lemma?

The real increment equals the signed traversal count of one label after the other three counts are eliminated. Using a circle increment only modulo one here would invalidate the argument. The open arc and the inequality including equality in §3 exclude the other lift. For larger arcs a monotone grid coordinate along the even subsequence suffices, even if the phase itself repeats. A tied angle is resolved by the same order after a fixed grid translation. A chord through a corner of a visited tile would be singular. A chord through some unrelated folded vertex is harmless.

A test based solely on four equal signs could miss a nested contour. The proof instead uses the common inside endpoint at each actual crossing. Replacing the chords on their inside sides preserves winding about a point strictly inside an unvisited enclosed tile. No assumption that the entire interior has one sign is needed.

## Finite attempts to falsify the result

The included program tries connected cyclic graphs on rows of sizes 1 through 4 with up to four distinct nonempty interval matchings. Repeated identical matchings would produce an unbalanced two-edge walk. A separate exact test uses diagonal phase coordinates on period tori for every ordered positive integer gap composition of denominators 4 through 10, including unreduced ones. All cyclic strings of consecutive selected residues are tried. A nonzero displacement on lifting a torus walk detects an infinite component. Zero displacement on all walks makes the torus component isomorphic to a finite lift. The edge count tests that lift for cycles. See [output](checks.txt). The universal argument is in [the proof](proof.md).

The triangle proof and partial treatment of singular petals in the cited sources have different scope. The proposed new step is the finite ordered graph argument combined with the wide-arc path and the winding walk. No earlier proof of this precise statement was located in the sources checked. Independent verification remains desirable.
