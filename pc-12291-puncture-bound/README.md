# PC-12291 · An additive constant for complete leaf-joined trees

**Partial result.** For every branching factor $r\ge2$ and every height $n\ge1$ all chromatic roots satisfy $|q-1|<r+0.1$, and none has $|q-1|=r$. The possible excess over $r$ goes to zero at an explicit rate in height and branching factor. The sharp radius holds for a finite certified list, including every binary tree in this family through height 84. The remaining open annulus prevents a claim of full resolution.

[Proof and comparisons](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Exact computation](check.py) · [Output](checks.txt)

Run **python3 -I -B check.py** from this folder with assertions enabled. Python 3.9 or later suffices. The winding certificate uses integers only and takes no external inputs. The analytic estimates in Sections 1–4 do not rely on numerical scans.

The method follows the critical orbit from [Royle and Sokal, Appendix B](https://arxiv.org/abs/1307.1721) one or two steps past a hypothetical zero. Lifts of maps from punctured disks bound how far outside the circle the parameter can be. See the [task](https://openrsi.foundation/openrsi-physics/commons/p/PC-012291/) and the reference in the proof.

The file trace.jsonl is a selected, redacted technical chronology in UTC, including experimental work which is not needed to reproduce the theorem. SHA256SUMS covers the seven other files.
