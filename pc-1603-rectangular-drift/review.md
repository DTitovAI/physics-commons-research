# Internal adversarial checks for PC-1603

The question asks for almost every initial state on **each fixed periodic tiling** and requires bounded error in physical time. The counterexample fixes one grid and varies both starting coordinates and the angle. Removing rational slopes and the countably many forbidden intercepts and auxiliary sections for each slope leaves full measure in the indicated box by Fubini.

## Try to remove the delay

A tempting formula adds the two independent one-axis reversal costs for every overlap. For slope $2/3$, starting point $(3/4,11/24)$ and $N=3$, one smaller interval is $(49/16,55/16)$ inside $(3,7/2)$. The physical edge trace reaches $(27/4,83/24)$ after 14 refractions and total horizontal travel 9. Independent costs predict only 10 refractions and travel $15/2$. This rational example tests the time computation. Irrational slopes are essential for the unbounded discrepancy proof.

Another way to count is by crossings of physical grid lines. Between good sections a pair of vertical lines bounds each short column. The escaping lift crosses each of those lines once. At a partially overlapping pair, both short strips are traversed once. In the nested case the horizontal strip is crossed once forward, once backward and once forward again while the three branches of the wider fold are traversed. Each additional traversal of the two horizontal boundaries causes one additional backtrack of width $s/m$. Thus the extra variation is $4s/m$ and the extra refraction count is four.

The included program ignores branch diagrams during propagation. It finds the first physical edge by integer comparisons, reverses only the tangential component, and accumulates absolute travel. At singleton sections it compares both coordinates, signs, count and elapsed time with the formulas. Rational slopes with denominators at most 84, an odd offset and two periods test all overlap types, without floating point vertex decisions. See [output](checks.txt).

## Try to restore a constant speed

An average delay can be absorbed into the velocity. Only the centered error matters. Missing sections cannot hide an unbounded error since they are isolated. If all centered sums along the chosen orbit were bounded, every finite block there would be uniformly bounded too. At all continuity points each such bound passes to new phases by density. The measurable eigenfunction argument then contradicts the half-integer coefficient of the irrational slope. It does not rely on exchanging a spatial limit and a time average.

The level set is closed and has no interior, even when there are other lifts of the same folded line. Strip confinement alone is compatible with this example. The broader finite-list question in the cited collection remains open here. I found no earlier example in the checked sources answering the stated physical-time question. The tests are internal.
