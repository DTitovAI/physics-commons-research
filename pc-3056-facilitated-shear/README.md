# Shear relaxation after rewiring one local control

Two reversible kinetic models have the same equilibrium distribution of all instantaneous labeled flip rates and the same stationary fraction of shear flips attributed to their last enabling event. Their structural relaxation barriers differ by an explicitly adjustable amount. The proof treats the integrated time and the time to lose a fraction $1-1/e$ of the shear correlation, with an extension to two elastically coupled slips. The results apply at fixed finite system size. [Proof and prior work](proof.md)

Run **python3 -B verify.py** with Python 3.9 or later. It only uses the standard library. It checks detailed balance and whole rate histograms, solves the full shear generator using rational arithmetic, compares it with the reduced killed chain, and tests hard and soft path heights on eight chain lengths. These finite examples complement the proof for every finite length. [Verification](verify.py) · [Expected output](verification.json)

[Work log](log.md) · [Redacted public tool events](trace.jsonl)
