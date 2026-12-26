# PC-8124 · A spatial wire with a period-six caustic

**Proposed full solution.** A smooth nonplanar embedded wire in three dimensions has a single-valued billiard map. The chord from each point in the family advances by one sixth of a turn in the chosen parameter. All these lines touch a common regular closed envelope inside their chords.

The construction solves a smooth initial-value problem with two scalar endpoint conditions. A horizontal adjustment and a vertical angle estimate give existence. There is no assumption of global integrability and no assertion that the wire has an elementary formula.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` in this folder with Python 3.9 or later. [Expected output](checks.txt). The program checks algebra and illustrates the dynamics. The proof establishes the needed signs without floating-point assumptions. The catalogue calls for expert review.
