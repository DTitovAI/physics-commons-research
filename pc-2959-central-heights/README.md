# Central phases in a finite height slab

Denis Titov · Independent researcher · [PC-2959](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2959)

**Proposed full written solution.** For each fixed $q\ge5$ in sufficiently high dimension the ordered centres are precisely the central height for odd $q$ and the two central heights for even $q$. The two choices of parity give two and four extremal ordered laws respectively. Every periodic maximum-entropy Gibbs law is a mixture of the indicated phases. The claim concerns the infinite lattice at fixed large dimension. No effective onset dimension is claimed.

Read [the main proof](proof.md), [boundary coding](cuts.md) and [infinite interfaces](interface.md) together. The question is motivated by [Peled and Spinka, `11.1.1](https://arxiv.org/pdf/2010.03177). The key external geometric results are [Peled and Samotij, Theorems 4.7 and 4.8](https://arxiv.org/pdf/1106.3594). The method needs both elementary boundary geometry and those two counting bounds. [Jenssen and Keevash](https://arxiv.org/abs/2009.08315) concern finite even tori. The argument here uses no interchange of the torus and dimension limits.

## Verification

* Run `python3 -B check.py` in this directory. [Output](checks.txt). The diagnostic checks 19 ordered ramps and inverts the shift for two geometries with 867 and 3,366 fillings. It exercises deep heights, multiple holes, masks and all slot assignments in the chosen tests.
* Run `lean Shift.lean` with Lean 4.35.0. [Source](Shift.lean) and [compiler record](lean-report.txt). The auxiliary statements formalize inversion, edge legality and range preservation for the single-region shift under the stated graph hypotheses. For `oddCut`, the inner endpoint of a crossing is odd, so its inside neighbour is even and all neighbours of that even vertex are inside. This proves the premise for a unit shift. The geometry, probability and limiting arguments remain written mathematics.

The project lists a Lean target. We request mathematical review of the written proof. There is no full benchmark formalization or official score here. Priority points for review are the opposite boundary conditions in (1), recovery from the small mask in (2), and the collar reconstruction for an infinite interface.

[Work log](log.md) · [Technical record](trace.jsonl) · [Hashes](SHA256SUMS)
