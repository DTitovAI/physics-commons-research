# PC-1320 · Forbidden density regions for electron-number convexity and dense alternating violations

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The classification in (3a) first selects density contrasts by a field-independent cost gap, then tests linear inequalities on the field. Section 2 gives a robustness criterion with explicit quantifier order. Section 3 constructs one enumerable list of forbidden potential balls on the indicated sum space. Sections 4 and 5 show how arbitrarily small perturbations produce arbitrarily long alternating violations with strict binding. The proof covers nonattainment and escape to infinity.

The arithmetic certificate concerns the finite seed. The continuum and category arguments are analytic.

## Reproduction

Run `python3 -B check.py` in this folder with the Python 3 standard library and assertions enabled. Compare with `check.txt`. The script checks 64 subsets, an independent 27-multiplicity calculation, finite allocations for 1 through 12 fragments, a degenerate core and 405 small minimax cases.

## Scope and provenance

The characterization is infinite. Its universal costs are free mixed-state constrained searches. Formula (2) also handles any separately specified semibounded realization by bounded perturbation on its fixed form core. The ball enumeration certifies strict failures given norm approximations. It need not terminate on convex fields. The remote nuclear construction allows fractional charges and changing the number of nuclei. Convexity for all integer-charge atoms or molecules is not decided here.

[Chen #3020](https://github.com/OpenRSI-Foundation/physics-commons/issues/3020) · [Proof at f5d0730](https://github.com/bochencs/pc1320-many-electron-convexity-characterization/blob/f5d073027542ab115c7d8a530f2999322aac189e/PROOF.md) · [Lewin](https://doi.org/10.5802/crphys.249) · [Di Marino, Lewin and Nenna](https://arxiv.org/abs/2409.08632) · [Lewin, Lieb and Seiringer](https://arxiv.org/abs/1912.10424) · [2026 article on the card, bibliographic record](https://doi.org/10.1021/acs.jpclett.5c03648)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
