# PC-6787 · Arbitrarily small Lipschitz slopes allow boundary nodal contacts of dimension greater than d-2

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006787/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** For every $0<\varepsilon\le1$ there is a Lipschitz patch of slope below $\varepsilon$ in dimension three and a nontrivial harmonic function vanishing there whose interior nodal contact set contains a compact subset of Hausdorff dimension at least $1+c\varepsilon^2$, for an absolute $c>0$. Disjoint Poisson data move a regular circle of boundary zeros of the normal derivative. Cellwise transport turns length gain into a mass bound, and segments with opposite signs certify actual approach by interior zeros. Products give the corresponding excess over $d-2$ for all $d\ge3$.

This addresses the small-slope Lipschitz problem. It leaves the continuously differentiable box-dimension question PC-6788 open. The fixed-amplitude construction also obstructs rectifiability. PC-6789 gives the stronger regularity endpoint by a separate choice of amplitudes.

## Sources

[Gallegos, p. 5, Further questions](https://arxiv.org/pdf/2201.12307#page=5) · [Kenig and Zhao, Dini boundaries](https://arxiv.org/abs/2102.07281) · [Kenig and Zhao, non-Dini examples](https://arxiv.org/abs/2212.01541) · [Kenig and Zhao, critical sets](https://arxiv.org/abs/2402.08881)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script uses rational inequalities for the derivative estimates, geometric series and schedule. The second independently samples a finite Poisson integral at two resolutions using floating point. Finite tests supplement the exact arguments in the proof.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
