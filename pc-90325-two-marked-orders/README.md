# One distribution for every perturbation in a network with merging paths

Denis Titov · Independent researcher · [PC-90325](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90325)

For the distributor and station networks in [§1 of the proof](proof.md), one distribution works at every root and for every perturbation at fixed rates. The construction composes two marked orders. There can be arbitrarily many stations with local returns. A seven-state example shows why an attempt to mix each circulation coefficient in isolation can fail even in this class.

This is a partial result. See [scope and comparisons](review.md), [work log](log.md) and [selected technical record](trace.jsonl).

Run `python3 -B check.py` from this directory with the standard library and assertions enabled. [Expected output](checks.txt). The program certifies two finite obstructions and tests the construction on rational rates. The general proof is analytic. The problem uses expert review.
