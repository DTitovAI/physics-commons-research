# The readout width for mobile Bell-sector memory

Denis Titov · Independent researcher · [PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063)

**Quantitative strengthening of [Qingyun Qian's issue 2968](https://github.com/OpenRSI-Foundation/physics-commons/issues/2968).** In two constant Bell-word sectors, for open uniform hopping and its contact-phase version, the optimal interval width for a prescribed nonzero signal below two has order $(L+1)/N$ for $N$ particles in $L$ sites. The probe works at every placement and uniformly over the input states in each sector. A bounded width suffices exactly at positive lower density. The order is sharp up to constants. The prefactor at a specified gap is not determined.

**Start with Sections 5, 6 and 9 of the [proof](proof.md).** Equation (8) is the main two-sided bound. Equations (1a) and (3) also give finite projection and preparation tests, and Section 7 explains the distinction between a limit criterion and a terminating decision algorithm. The basic commutator test, the mobile example and the shallow-basis obstruction overlap the earlier public work.

## How to check

Read [the proof](proof.md) and [the literature comparison and stress tests](review.md). Run `python3 -I check.py` with plain Python 3.9 or later and compare [checks.txt](checks.txt). In a Lean 4.35.0 project with Mathlib, run `lake env lean Bounds.lean`. See [the source](Bounds.lean) and [the local compiler report](lean-report.txt). The scripts and auxiliary lemmas check finite steps only. There is no official automatic verifier for this card.

[Research log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)
