# PC-90370 · Exposure and imbalance in an exact two-site CZ gate

Denis Titov · Independent researcher

[Proof](proof.md) · [Limitation of the potential family](ceiling.md) · [Source comparison and internal review](review.md)

For any duration and independent complex lasers subject to the stated caps, the dimensionless exposure exceeds 2.52512 even after an explicit imbalance penalty is subtracted. This improves the unconditional floor 2.480079367706997… in the proposal. The existence of a pulse below 2.931287735220 is unresolved.

## Reproduce

From this folder, with Python 3.9 or later and assertions enabled, run

    python3 -B check.py
    python3 -B stress.py

The first script is the rational certificate used by the proof. The exact output is [checks.txt](checks.txt). Only the 4096-cell result is needed. The second is an optional diagnostic for the dynamics and constants. Its floating tests are separate from the proof.

[Development notes](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)
