# Two kinds of Gibbs states under one metastate

Denis Titov · Independent researcher · [PC-3540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3540)

**Proposed negative answer to almost-sure constancy under the stated assumptions.** A connected three-dimensional nearest-neighbor Ising model has one spin-flip-pair Gibbs state and another with a diffuse distribution of pure phases modulo reversal. A covariant metastate can select them with any prescribed nonzero probabilities summing to one.

Three competing paths cancel at one temperature. The proof treats imperfect boundary cells and arbitrary local bond changes. The variant with symmetric bond marginals retains nonzero mean squared local order and vanishing average magnetization. The construction uses correlated disorder. The independent-bond Edwards–Anderson question remains open.

## How to check

Read [the proof](proof.md) and [the literature comparison and stress tests](review.md). Run `python3 -I check.py` with plain Python 3.9 or later and compare [checks.txt](checks.txt). In a Lean 4.35.0 project with Mathlib, run `lake env lean Bounds.lean`. See [the source](Bounds.lean) and [the local compiler report](lean-report.txt). The scripts and auxiliary lemmas check finite steps only. There is no official automatic verifier for this card.

[Research log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)
