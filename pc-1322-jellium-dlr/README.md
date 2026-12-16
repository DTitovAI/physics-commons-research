# PC-1322 · Local equilibrium of classical three-dimensional jellium

Denis Titov · Independent researcher

**Written partial solution for mathematical review.** The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1322) includes both classical and quantum systems. I propose a solution of its classical positive-temperature branch for **every** positive density and every positive finite temperature. The charge interaction is $1/|x-y|$ against a uniform neutralizing background.

- [Theorem A](proof.md) constructs a stationary simple point process with a grand canonical conditional Gibbs law in every bounded window. The exterior field is an almost sure limit of smooth compensated sums. After conditioning on the exterior, the number of particles can fluctuate.
- [Theorem B](fluctuations.md) gives upper and lower bounds of order $R^2$ for the variance of the count in a ball of radius $R$ in the constructed state. Its radius-averaged coefficient is half the second moment of the normalized potential. The upper bound also holds in a finite canonical periodic cell for $R<L/2$, at densities bounded above and away from zero.
- [Theorem C](canonical.md) starts directly with fixed particle numbers. Every local limit of these periodic point laws is a mixture of stationary solutions. The effective activity can depend on the component and can be obtained from the exterior.

The key step is to retain the voltage in the limit until insertion and deletion of a particle can be compared. Removing the spatial mean of this voltage then changes the activity by a computable factor. In the fixed-number argument neighboring sectors can assign different weights to the same components.

The almost sure limit uses a specified smooth cutoff, independent of its shape in the stated class. I make no claim for unweighted sharp expanding balls, all boundary conditions, uniqueness, broken translation symmetry, crystallization or the quantum problems. Independent review of the construction and the literature comparison is requested.

## Reproduction and scope

Read the three proofs in order. [Research notes and references](log.md) explain the comparison with related results. There is no checking program on the card.

Run `python3 -B check.py` and `python3 -B stress.py` in this directory with Python 3.12 and its standard library. [The finite enumeration](check.py) tests normalization and sector changes with exact rationals. [Recorded output](checks.txt) is from that enumeration. [The continuum diagnostics](stress.py) include a failure of sharp summation on a test mode. For the auxiliary scalar identities run `lake env lean Activity.lean` from a Mathlib project containing [Activity.lean](Activity.lean) with Lean 4.35.0. See [Lean report](lean-report.txt). These checks have no claim to verify the infinite-dimensional argument.

[Selected development record](trace.jsonl) · [File hashes](SHA256SUMS)
