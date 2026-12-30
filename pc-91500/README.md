# PC-91500 · Four preselected synchronized twin-sign trials suffice at every positive tetragonal strain

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91500 · Do two levels of twinning per grain suffice uniformly at small tetragonal strain?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91500) · [Proposal #14437](https://github.com/OpenRSI-Foundation/physics-commons/issues/14437) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/martensite-twin-depth/blob/16e8e321f128d2e9d8fdee93a48fde746c1a8efb/proof.md)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes for every $d>0$, with one simple twin and a partner of depth at most two. Fix the edge correspondence, sign references and common variant in each grain arbitrarily, then the reference trial and the three simultaneous single-sign flips include a success. At least four of all eight synchronized trials work, each allowing the six choices of simple side and edge.

## Relation to prior work

Xinglang Zhang and Zhiqing Cui establish, among other results, the generic fixed-geometry small-strain case. The [earlier preprint H](https://hexagonmath.org/pdf/2612.01989v1) already answers the existence question for all positive stretch ratios. I use its signed crossings and degree calculation. Its count of 48 successful labels among 288 leaves the positioning of successful tests unspecified. The new guarantee prescribes a set of 24 tests in advance.

The full-solution label refers to coverage. Priority for existence belongs to the prior literature. The contribution here is the prescribed menu and the half-cube guarantee in §§3–4. Optimality in §5 concerns the abstract parity certificates alone. The simple side remains free and fractions can vanish.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

Checks cover 15 initial pairs, 56 putative failure sets of size five, eight four-trial neighborhoods, 92 projected libraries of at most three codes and one rational generic example. The catalogue lists expert review and provides no automatic checker.
