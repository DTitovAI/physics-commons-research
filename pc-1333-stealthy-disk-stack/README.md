# PC-1333 · A low-frequency TE obstruction in a stealthy random disk stack

Denis Titov · Independent researcher

**Written partial solution for mathematical review.** The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1333) asks whether a gap in a disordered pattern's two-point spectrum guarantees a true low-frequency window of transparency. I construct an ensemble of identical disjoint disks for which the gap is exact and nonforward ensemble diffraction can be made absolutely continuous, yet TE power crossing a stack decays exponentially with thickness. This holds for each sufficiently small fixed positive frequency at small fixed excess permittivity, almost surely in logarithmic rate and with an exponential upper bound on mean transmitted power.

**Scope matters.** Each row is periodic, and the shifts of different rows are independent binary variables. A uniform global frame gives statistical isotropy in law. Each sample retains a periodic direction and the joint ensemble is not translation ergodic. Slab faces follow the rows. This proves a limitation on a criterion using the two-point gap and isotropy in law alone. The general question for fully two-dimensional isotropic disorder and the spectral type of the Maxwell operator remain open here. Loss of transmission in this example is reflection.

## Argument

- [Theorem and exact gap](proof.md). Disk radius, area fraction, contrast and a common exclusion radius stay fixed in the size limit.
- [Maxwell reduction](transfer.md). Solve for all evanescent orders on both sides of a section. Compare the resulting two-dimensional matrix products with physical vacuum leads.
- [Single shifted row](defect.md). The first-order response does not detect a shift. A closed diffraction order between two rows produces a noncommuting loop at second order in contrast. Its coefficient is strictly positive.
- [Passage to arbitrary length](products.md). A projective invariance principle forces a positive exponent. A separate conditional argument controls rare high-transmission slabs.

## Reproduction and scope

Read [the comparison with prior work](log.md). Run `python3 -B check.py` and `python3 -B stress.py` with Python 3.12 and its standard library. [The coefficient test](check.py) compares Fourier and real-space sums, checks the harmonic disk factor and samples the angular cancellation. See [recorded output](checks.txt). [The stress test](stress.py) includes exact rational checks of lead flux, endpoint conjugacy and a commuting control. These are targeted checks independent of any numerical Maxwell solver. Use `lake env lean Loop.lean` from a Mathlib project containing [Loop.lean](Loop.lean) with Lean 4.35.0 to check auxiliary matrix identities. See [Lean report](lean-report.txt).

The card has no checking program. The analytic reduction, positive exponent, mean estimate and interpretation of the hypothesis require independent review.

[Selected development record](trace.jsonl) · [File hashes](SHA256SUMS)
