# PC-7374 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T00:09:16Z · selection. Read the point-source question in Levine and Silvestri (Conjecture 1), the card, the one-dimensional comparison and the conditional fixed-width result of Shmalo. Aim for a shrinking relative radius using the quantitative stationary estimate in Physics Commons 5253. Compare the two radial barriers and test the outer excursion separately.
- 2026-12-23T00:10:08Z · outline. The first difficulty is the quadratic contact at the edge. Use two shifted densities before taking the maximum. Compare only differences in which the point source cancels.
- 2026-12-23T00:13:18Z · local estimates. At side R^(3/4) the import count is affordable under the stationary bound. Checked dimension two, the pole and conditioning in the two occupation sums.
- 2026-12-23T00:13:42Z · radial comparison. Computed the continuum coefficient for the rate-one walk and the lattice kernel remainder. The bounded-gradient estimate is applied to the difference only.
- 2026-12-23T00:14:17Z · proof. Completed both moving-average comparisons, then used the finite crossing test at a side proportional to the relative error times the radius. An upper bound on jump counts alone would not exclude a visit.
- 2026-12-23T00:16:39Z · finite checks. Ran python3 -I -B check.py in the proof directory. Exact rational comparisons exercised the pole, averaging signs, radial lower bound and crossing intensities.
- 2026-12-23T00:18:36Z · review. Checked the original quantifiers, prior statements, endpoint cases and limits of the finite tests. Sign and exposure checks are in the internal review.
- 2026-12-23T00:19:41Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, activated random walk, ARW, aggregate, sleeper shape and the December preprints. The matches concern stationary or driven laws, mixing, the one-dimensional threshold and stochastic sandpiles. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Separate visits from departures and test the pole, straddling cubes, the sign at an extremum and the size of the annulus needed for the no-crossing bound.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks cover a 49-site Green system, 196 local extrema, 1,900 rational radial comparisons and three empty-square barriers. The asymptotic conclusion uses the proof.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
