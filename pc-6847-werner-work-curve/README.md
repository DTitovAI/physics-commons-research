# Reproducing the qutrit channel cost

The [proof](proof.md) gives the exact worst-case purified distance for each pure-qubit budget and every target mixture of the symmetric and antisymmetric qutrit Werner–Holevo channels. It gives circuits as finite isometries followed by a finite uniform twirl.

Run with Python 3.10 or later and NumPy. No network or benchmark files are needed.

    python -W error -B verify.py

The verifier checks the zero-bit endpoint with rational matrices, the one-bit interpolation over the quadratic field, and the integer-work example by rational square-root enclosures. It also tests reference inputs using singular values of output factors. The two prior endpoint upper bounds are cited theorems. [Local output](verification.json) · [Public source and verification record](trace.jsonl)
