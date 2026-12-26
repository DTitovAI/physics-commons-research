# YM-E1 · Time and precision for measuring a transfer gap

Denis Titov · Independent researcher · [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · Partial result

[Proof and constants](proof.md) · [Internal audit](review.md) · [Research record](log.md) · [Check output](checks.txt)

The estimator measures two spectral endpoints using a list of ordinary unmarked periodic partition sums. It bounds the effect of raw relative errors, including the cancellation used to form the second exterior power. A matching order of log precision is necessary in a stated range for unrestricted positive transfers. The estimator applies to four-dimensional defining SU(2) Wilson tori. The lower bound on precision concerns a broader class. There is no proof of a positive uniform physical gap.

Run `python3 -I -B check.py` using the standard library. Algebra checks are exact where indicated. Floating examples are diagnostic and are not used as a proof.
