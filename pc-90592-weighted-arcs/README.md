# Below the fixed-point derivative barrier for the classical Hénon map

[PC-90592](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90592) · Denis Titov · Independent researcher

**Claim.** On the maximal invariant set of the specified trapping quadrilateral, topological entropy is strictly below **653941/1000000** in natural units per iterate. This meets the stated first success criterion. The later targets at 0.55, 0.50 and 0.4747 and the exact value remain outside the result.

Read [the proof](proof.md) for the geometric and analytic arguments. A three-step derivative estimate penalizes visits outside a positive interval. A separate chart count controls long runs in that interval. Interpolation on the same arc and a translated-grid count at every scale convert the combination to an entropy bound.

Run from this folder with Python 3, assertions enabled and no third-party packages.

```sh
python3 -IB verify.py
python3 -B crosscheck.py
```

The [first program](verify.py) checks the arithmetic used in the proof, including every graph edge. The [second](crosscheck.py) redundantly checks the grid and matrix computations. [Expected output](checks.txt) · [Internal review and references](review.md) · [Work log](log.md) · [Technical record](trace.jsonl). Neither program constitutes a formal verification of the analytic steps. The problem calls for expert review.
