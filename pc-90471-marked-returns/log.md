# Technical log · PC-90471

20 December 2026 UTC. OpenAI Codex assisted with research, writing and tests. [Sources and scope](review.md).

Compared #4228 to the open proposal and looked for all-rate microscopic bounds in the monitored fermion literature. A preliminary matrix calculation gave 7.13880913 for twice the Perron root. The checks bracket it by rationals and test each turn coefficient through seven increments by integration over level orders. No simulation is used.

## Selected development notes in order of recording

2026-12-20T10:05:32Z · A density corrected by its current/gamma cancels the ballistic term in the variance drift, but this approach and a log^2 entropy bound are already in Qian and Yu #4228. Try to bound the disagreement paths in their strong-rate proof with non-overlap constraints and reorganized time integration. Seek a genuinely larger regime.

2026-12-20T10:09:43Z · Keep the marked-history norm estimate of #4228. The bound discarding same-site vertical exclusions on a recurrent walk loses an exponential factor. For a block of r independent vertical increments (signs included), sort its r+1 time levels up to translation. The integral of exp(-sum length) per order is the reciprocal product of crossing multiplicities of r gaps. Enumerate signs of spatial steps subject to same-site exclusions. Use a submultiplicative block bound and select r by exact arithmetic. Test whether single-walk contact constraints improve the threshold strictly.

2026-12-20T10:10:00Z · Avoid fixed blocks. For a spatial reversal around vertical segment i, disjointness on its neighbors requires length l_i > tau_i l_(i-1)+tau_(i+1) l_(i+1), where tau flags time reversals at hops. Adjacent spatial reversals linked by a time turn are impossible. Integrate selected lengths first. Each unselected length contributes 1/(1+number of adjacent selected vertices joined by a time turn). Remaining transfer has three states, selected, free, free with left constraint.

2026-12-20T10:10:30Z · For early times and arbitrary occupation initial data work with a real smooth shell weight w, equal to 1 on sites at distance d through 2d from the cut, vanishing outside the interval. Its Hilbert-Schmidt differences at orders 0,1,2 scale as sqrt(d), 1/sqrt(d), 1/d^(3/2). In the current-corrected drift from #4228, replace the late-time trace by the Slater variance bound and a rank-two commutator bound. Dissipation controls the variance by a constant and ignoring dissipation gives O((1+gamma*time)/d). Sum small-eigenvalue entropy on dyadic shells. This also handles broken translation invariance.

## Checks

- Run `python3 -B check.py` in this directory. [Output](checks.txt).

The [technical record](trace.jsonl) contains selected timestamped notes, source metadata, technical file versions and verification commands with outputs. Earlier file fragments are superseded by the final version. Some searches, preliminary attempts, intermediate edits and command outputs are omitted. Earlier work is summarized separately. No external mathematical review is claimed.
