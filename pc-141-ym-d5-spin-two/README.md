# PC-141 · YM-D5 · Four diagonal channels in 2+1 dimensions

[Theorem and proof guide](proof.md) · [Scope and sources](5-comparison.md) · [Internal audit](audit.md) · [Development record](log.md)

Conditional partial result. Read [hypotheses](1-inputs.md) before using the estimates. The main new calculation is a test for a conserved tensor using only four diagonal covariances, with mass-window consequences under an ultraviolet assumption. A separate part treats the ambiguity of the centered pair extension and a local differential insertion.

Local finite checks use only the Python 3 standard library. Run from this directory.

    python3 -I -B axes.py
    python3 -I -B windows.py
    python3 -I -B projector.py
    python3 -I -B shells.py

Compare [captured outputs](check_output.txt). The [manifest](SHA256SUMS) covers the other files. The project requests expert assessment. No official automated verifier or independent assessment is reported.
