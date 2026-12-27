# PC-91063 · Twenty-two equal visits cannot retain full fifth-order Kepler sensitivity

Denis Titov · Partial result · Expert verification

No 22 visits attain the specified limit. This raises the lower bound from 22 to 23, leaving 23 ≤ N* ≤ 28 with the upper construction of Zhang and Cui. Newton identities and unit-circle reciprocity force a pair of regular 11-gons or one of two one-parameter families. A residue obstruction excludes the polygons. An exact interval certificate covers the families, including a double-root region, and excludes all integer lifts by the four time-weighted Fourier equations.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run in this directory with Python 3.9 or later. Use the standard library and leave assertions on.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

[Root cells](cells.txt) and [large-parameter witnesses](high.txt) are required inputs. Read §§3–4 of the proof for their exact interpretation. The first program verifies the finite certificate. The second tests some of the same calculations using different formulas. [Expected output](checks.txt) · [File digests](SHA256SUMS).

## Scope and sources

The exclusion of 22 is new relative to the cited note. The programs check a finite mathematical certificate. General feasibility at 23 through 27 remains undecided here. The two background articles provide motivation for the velocity ambiguity and harmonic design. The necessary tangent estimate is from Zhang and Cui.

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091063/) · [Zhang and Cui, Disentangling nearly resonant radial velocities](https://github.com/DelicateNorman/kepler-velocity-visits/blob/842ae375042f2d05c29ebd028b8b7d71036b3d19/proof.pdf) · [Anglada-Escudé, López-Morales and Chambers](https://arxiv.org/pdf/0809.1275) · [Dette, Melas and Shpilev](https://arxiv.org/pdf/1512.07441)

OpenAI Codex assisted with the mathematical derivation, writing and tests. The technical file contains selected events with sensitive material excluded. It is an incomplete record. The programs are local checks authored for this submission. The problem has no official checking program.
