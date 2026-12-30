# PC-91426 · A sharp global separation bound for five normalized Kerr diameters

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91426 · Do five projected diameters of a Kerr critical curve separate spins at the sharp small-spin rate?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91426) · [Proposal #14111](https://github.com/OpenRSI-Foundation/physics-commons/issues/14111) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/kerr-five-diameters/blob/c682a678155b89e2e2f3b35845405de6db55d426/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For every admissible pair, the root mean square difference between the two sets of five labelled widths, each set divided by its own mean, is at least $\frac{7}{13122\sqrt{2}}\min(b,b^\prime)^4\,|d-d^\prime|$. A scalar flow absorbs the scale difference, two five-point tests control arbitrary relative rotations, and a reproducible interval certificate verifies the derivative bounds throughout the physical domain.

## Relation to prior work

Zhang and Cui proved the sharp inequality when the smaller projected spin is sufficiently small and established sharpness. This proof uses their parametrization and expansion at zero and removes the small-spin hypothesis.

This is a computer-assisted proof for the ideal critical curve as defined in the question. It makes no inference about measurement errors or emission. Please scrutinize the scale cases in §5 and the two derivative charts in §§6–7. Both runs share the formulas and are internal checks.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ and a C++17 compiler with round-to-nearest IEEE binary64 and correctly rounded square root. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The driver checks the scalar polynomial and margins, then runs two complete covers using different subdivision rules, switch points and outward rounding. Both must reach PASS. The 392 additional rational tests check algebra only. The interval program in [check.cpp](check.cpp) is part of the proof. The catalogue lists expert review and provides no automatic checker.
