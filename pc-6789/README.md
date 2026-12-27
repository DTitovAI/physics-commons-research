# PC-6789 · Boundary nodal contacts of non-sigma-finite length on a C1 graph of arbitrarily small slope

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006789/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** In dimension three an arbitrarily small-slope $C^1$ patch carries a compact subset of genuine boundary nodal contacts of Hausdorff and upper box dimension one, supporting a probability measure of uniformly vanishing linear density. Its length measure is not sigma-finite. The graph gradient has modulus $O(1/\sqrt{\log(e/t)})$. The example uses separated Poisson data with amplitudes decaying as the inverse square root of the generation, so the slopes vanish while the product of local length gains diverges. Products yield failure of countable $(d-2)$-rectifiability in every $d\ge3$.

The Lipschitz counterexample for PC-6787 would already answer the unrestricted question. The added result here is the continuously differentiable example at critical dimension. The dimension assertion concerns the exhibited compact subset only. No resolution of PC-6788 is claimed.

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
