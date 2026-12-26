# PC-1603 · A periodic rectangular tiling with unbounded deviations from uniform drift on a set of positive measure

**Proposed full solution.** The three alternatives in PC-1603, with linear escape defined there by bounded position error relative to a constant velocity in unit-speed physical time.

A fixed rectangular grid with alternating widths $3/2,1/2$ and heights $5/4,1/4$ has an unbounded ray with empty-interior closure for a positive-measure set of initial states. Its deviation from $tv$ is unbounded for every vector $v$. Folding gives extra travel when one fold interval fits inside another. For irrational slopes $1/2<m<3/4$ the containment count is a rotation count on an interval of length $m/2-1/4$. Bounded discrepancy would force this length into $\mathbb Z+m\mathbb Z$. Physical edge tracing checks the exact time and refraction formulas.

I found no earlier submission indexed to PC-1603. The source collection asks a broader question about a finite list of typical behaviors. This example concerns the specific time-parametrized trichotomy in the problem statement.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001603/) · [Proof and sources](proof.md) · [Internal review](review.md).

The rays stay in a strip. The geometric strip version and the broader finite-list question remain open here. This grid uses different rectangles. The argument shares only the standard folding principle with the cyclic quadrilateral tree problem.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
