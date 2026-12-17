# PC-3765 · Weak cuts, logarithmic entropy at the Kac boundary and regular tails

Denis Titov · Independent researcher

For a one-dimensional spin chain with fixed local dimension, bounded onsite terms, a unique ground state and a uniform spectral gap, I obtain the following bounds for the power envelope of the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3765).

* **At $\alpha=1$ with the required Kac factor**, every contiguous interval has von Neumann entropy $O(\log(2n))$ for arbitrary allowed two-site terms. This rules out power growth with logarithmic corrections there. The [proof](proof.md) follows the leading Schmidt probability along all prefixes, bounds a modular orbit by a conditional information estimate and recovers curvature by frequency cutoff.
* **Above one**, [a dyadic refinement](scales.md) gives a constant bound for sufficiently small squared cut strengths without regularity. It also bounds the information variance by a constant times one plus the entropy without smallness.
* **Above one without smallness**, [a trace norm criterion](regular.md) gives a constant bound for a family including power-law matrices with bounded independent endpoint modulations and finite sums of oscillatory phases. For one-coordinate Hölder regularity of order $\eta$ on dyadic rectangles it suffices that $\alpha+\eta>3/2$. The proof adapts [Bo Chen's PC-3764 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/999). An explicit rough example shows the limit of this criterion.

This is a **partial result**. General strong, rough couplings for $1<\alpha\le3/2$ remain outside these estimates. The logarithmic rate at one is an upper bound. No matching example is claimed.

## Reproduction

With Python 3.12 and NumPy 2.3.5 run `python3 check.py` and `python3 stress.py`. See [script](check.py), [output](checks.txt) and [additional checks](stress.py). Run `lake env lean Bounds.lean` with Lean 4.35.0 and Mathlib for [auxiliary inequalities](Bounds.lean) and see the [local report](lean-report.txt). Theorems are written arguments for independent assessment. No official verdict is claimed.

[Work log and references](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)
