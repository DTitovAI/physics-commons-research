# Quantum backflow on every open positive-momentum band

The main result concerns the free one-dimensional single-interval Bracken–Melloy operator. We prove that each bounded open positive-momentum band already carries infinitely many independent backflow directions, derive a bound at high momenta and determine the essential spectrum on the full positive half-line. A separate detector calculation gives the exact transition between possible and impossible backflow after Lorentzian time averaging with a lower energy cutoff. Earlier work and the November 2026 preprint by Maeda are credited in the main proof. This is a partial submission to Problem 13. [Main proof](proof.md) · [Detector and concentration bounds](detector.md)

Run **python -B verify.py** with Python 3.10 or later and python-flint 0.8.0. The script needs no network connection. It integrates polynomial moments to enclose three variational lower bounds for sharp time intervals, checks the high-momentum constant, certifies the Bessel signs and encloses the detector current of an explicit square-integrable wave packet. The infinite-dimensional assertions use the written proof. The program in this repository is a local control. [Script](verify.py) · [Spectral computation](spectral_check.py) · [Expected output](verification.json)

[Work log](log.md) · [Redacted public tool events](trace.jsonl)
