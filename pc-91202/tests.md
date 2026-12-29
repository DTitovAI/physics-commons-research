# Reproduction

Use Python 3.9 or newer from this directory. Both scripts use only the standard library, with explicit failure on a violated check.

    python3 -IB check.py
    python3 -IB stress.py

[check.py](check.py) verifies the rational identities on the constants, the completed squares after including the spatial mean-zero terms, and the endpoint and tangent sign tests. See [output](check_output.txt). The finite grid is a diagnostic for the algebra.

[stress.py](stress.py) integrates the spreading-front competitor by exact polynomial quadrature in scaled coordinates, including the valley atom. It checks the score at 100 rational parameters. At the optimum omitting the early atom spuriously adds 2/125. It also checks constants for two examples violating the sufficient conditions. See [output](stress_output.txt).

The general integral inequalities, smoothing and physical reduction require mathematical review. No program is used to approximate an infinite-dimensional optimum.
