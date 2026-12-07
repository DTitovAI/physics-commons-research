# PC-852 · One-sided detection of the spin singlet

Denis Titov (DTitovAI), 7 December 2026. AI-assisted partial result for review.

[Manuscript](one-sided.pdf) · [Source](one-sided.typ) · [Work log and references](log.md) · [Redacted technical record](trace/) · [Local replay](replay.txt)

The source emits one singlet per trial and Bob detects perfectly. With all misses retained, a 6 × 51 Bell test excludes locality for every efficiency of Alice above

    η₀ = 48 / (30√(2−2/√5) + 30√(3+2/√5) + 12(1+√5) − 54)
       = 0.63509207805479045…

This gives an upper bound for the unrestricted one-perfect-detector problem. With Alice restricted to the six specified icosahedral spin axes and Bob free to choose any projective spin direction, an explicit local model attains the endpoint. It uses one setting-independent measure. The exact unrestricted threshold and the equal-efficiency case remain open here.

## Reproduce

In this directory, with Python 3.9 or newer, run

    python3 -I -B verify.py --upper-only

This checks the Bell bound using 729 deterministic strings and the separate bit-versus-qubit example. For the matching six-axis model, run

    python3 -I -B verify.py

The second command also needs a C++17 compiler named c++ on the path. It generates the facet normals in a temporary directory. Neither command downloads data or calls a solver. The expected output is in [replay.txt](replay.txt). This is our own verifier. The project lists PC-852 for expert review.

Original text and data are provided under CC BY 4.0. Original Python and C++ code is provided under the [Apache License 2.0](../LICENSE-APACHE-2.0.txt).
