# PC-1434 · One-pulse tests for short control descriptions and a cut classification at equal constant-time reachability

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/) · [Proof](proof.md) · [Internal review](review.md)

Both questions in the explicit pulse-list model with stated time, amplitude and encoding conventions. We treat operator-norm gates and pure-state transfer, separating a prescribed closed tolerance from robust inverse-polynomial accuracy.

A one-pulse resolvent and a closed spectral filter recover the optimal bit length within a factor two and an additive constant. A separate continuous criterion characterizes robust ease. In tree libraries the maximum binary cut cost of a source block on the destination tree characterizes inclusion for gates and unrestricted transfers. A weighted version characterizes fixed inputs. Identical balanced tree shapes with the same real and finite-record reachable sets can require one versus N/2 amplitude entries for a phase flip. Under polynomial active width, bounded addressing cost and polynomial time and norm bounds even exponentially many labels permit uniform compression.

For gates a determinant detects a single bad direction. In the tree model disjoint paths force phase errors on paired inputs. The separation uses many simultaneously addressable controls. The polynomial-width compression uses moments of sampled Hamiltonians even when their mean is not an admissible control.

[Bo Chen #3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) gives finite-budget tests, interval averaging and separations including an order embedding. We use the short-window estimate and compare against that proof. The new concrete classification applies to arbitrary pairs of nested-block libraries with a constant time cap.

[Jacobs](https://arxiv.org/abs/1304.0819) · [Kökcü et al.](https://arxiv.org/abs/2104.00728) · [Larocca et al.](https://arxiv.org/abs/2109.11676) · [Oszmaniec et al.](https://arxiv.org/abs/2007.10885) · [Previous proof](https://github.com/bochencs/pc1434-open-loop-quantum-control-characterization/blob/9bad510517efb35090658a35eca60a19758f8c39/PROOF.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Direct checks cover all sign masks through eight leaves, directed widths through 256 leaves, a finite resolvent, a bad eigenvalue and dyadic phase compression.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
