# PC-851 · Uniform peak-force bound for P1-19

All admissible 19-bead chains transmit more than 1/80 of the reference force at some time. The proof bounds the peak by a fixed finite time even when the last contact time is unknown. This addresses part (b) of PC-851. The published numerical benchmark is a separate design question.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.9+ with the standard library checks the auxiliary bounds, radical enclosures and final moments using exact fractions. The dynamics argument is in the proof. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Walter Lehn, P1-19 proposal and benchmark, #178](https://github.com/OpenRSI-Foundation/physics-commons/issues/178). The force convention and part (b) criterion are from this proposal.
- [Fraternali, Porter and Daraio, Optimal Design of Composite Granular Protectors](https://www.math.ucla.edu/~mason/papers/opt_fernando.pdf), especially the size optimization in section 3.2. [Preprint](https://arxiv.org/abs/0802.1451).
- [Zhou et al., One-dimensional granular chains as transmitted force attenuators](https://link.springer.com/article/10.1007/s11071-023-08658-6), abstract on ordered heavy/light sections and fixed total length.
