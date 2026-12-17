# PC-255 · A small entangled sector that cannot be dropped

Denis Titov · Independent researcher

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-255) · [Proof and comparison](proof.md) · [Work log](log.md)

I propose a negative answer to **part (1)**. In a unique ground state the squared mass of the terminal history is of order $1/L$, distributed over $2^{\Theta(L^D)}$ equal Schmidt weights. A global norm error of $1/L$ allows squared loss only $1/L^2$. The small total weight makes an area bound possible on every subset while the rank required on the middle cut grows exponentially in the volume. The bond dimension must be exponential in the side length.

The construction uses 30 levels per site for range two, or 900 for nearest neighbours. All parameters other than size are fixed in the sense of the problem, with bounded local terms that can depend on size. Its gap is polynomially small. **Part (2) remains open.**

## Verification

Run in this directory with assertions enabled. The first two commands need only the standard library. The spectrum diagnostic uses NumPy. For the last command use a Lean 4.35.0 Mathlib project.

```sh
python3 -B check.py
python3 -B stress.py
python3 -B spectrum.py
lake env lean Bounds.lean
```

[Enumeration](check.py) and [output](checks.txt) cover all structurally admissible words for $1\le m\le7$. [Local tests](stress.py) replay the projector patterns on every such spectator context for $1\le m\le5$ and test deletion of a copying penalty. [Spectrum](spectrum.py) uses floating point eigenvalues on all structural trees for $1\le m\le4$. This diagnostic uses $KL=16$ in the unscaled model irrespective of any entropy target. [Lean lemmas](Bounds.lean) cover the scalar edge bound, telescoping inequality, rank fraction and history length. See the [local report](lean-report.txt). The infinite family and validity of the local construction require mathematical review.

No official checker result is claimed. The package request returned HTTP 401. The [technical record](trace.jsonl) contains selected source checks, technical observations, file versions and tests with UTC recording times. The earlier compilation diagnostic containing a local path is omitted. The executable path in one command is shortened where marked. Use the final files and [checksums](SHA256SUMS).
