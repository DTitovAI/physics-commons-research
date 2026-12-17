# True planar sections of the four-variable entropy cone

Denis Titov · Independent researcher · [PC-4430](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4430) · Partial result

For a family of two-planes meeting the relative interior, I obtain a nonsemialgebraic arc of the true section boundary. Except at the endpoint all elemental Shannon constraints are strict there. A quantitative bound limits how many scales a single straight piece can span. If **no** plane gives the requested segment-free arc, full non-Shannon facets must cover an open dense subset of the positive-coordinate upper boundary in §5. I have not excluded that alternative.

* [Basis](coordinates.md) · [Section theorem and facet alternative](proof.md) · [Scalar estimates and finite witness](witness.md).
* [Dougherty, Freiling and Zeger, §§IX–XIII](https://arxiv.org/abs/1104.3602) ask the curvature question and give the outer inequalities. The basis comes from [Matúš and Csirmaz, §6](https://arxiv.org/abs/1310.5957). See also [Csirmaz on the region](https://arxiv.org/abs/2509.12439) and [Matveev and Romashchenko on stability](https://arxiv.org/abs/2512.02767).
* [Csirmaz](https://arxiv.org/abs/2612.21228) derives a nonsemialgebraic projection and describes Takahashi's earlier result for the full cone. [Mergen, Theorem 1](https://www.gokhanmergen.com/agentic-information-theory/papers/entropy-region-double-markov-ingleton.pdf) gives the scalar orders used here. His separate equal-entropy family (6) lies on Shannon faces, e.g. $H(C\mid ABD)=0$ identically by Table II. Here the plane passes through the interior. I derive the scalar input again with a binary lift on a translated shell.
* The support coordinates are shared with my companion PC-4429 study. The proof here uses no result of that study. The idea of reserving a correction in positive directions was suggested by my [measurement work](https://github.com/OpenRSI-Foundation/physics-commons/issues/2346).

## Local checks

Run `python3 -B check.py` and `python3 -B stress.py` here, Python 3.12 standard library. The [first output](checks.txt) includes direct entropy enumerations and a negative control. The second verifies the cap and arithmetic for $g(10^{-6})>3\cdot10^{-9}$, along with a purely polygonal comparison. [Lift.lean](Lift.lean) checks auxiliary algebra with `lake env lean Lift.lean` in Mathlib under Lean 4.35.0, see [report](lean-report.txt). The [official checker output](check_output.txt) from [OpenPhysics-Bench](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) reports the missing full `Solution.lean`. It does not evaluate the partial written results.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)
