# Dissipation from six low shell powers or from incomplete spatial increments

Denis Titov (DTitovAI), independent researcher · 12 December 2026 · [PC‑4608](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4608) · Partial result

For the fixed forced surface quasigeostrophic problem, a relative statistic of the six directly damped shells decides vanishing dissipation up to a necessary and sufficient test. As viscosity decreases, the viscous share tends to zero exactly when a specified outer-to-inner weighted power ratio tends to $2.64969373195\ldots$ from below. The difference controls even non-power-law rates up to factors. Under nonincreasing mean power per mode in those shells the viscous share is at least $0.13079245$. We have not proved this ordering for the actual law.

* [Proof of the low-shell test](threshold.md), including quantitative two-sided bounds, the best interval from calibrated viscosity and relative low powers under the two balances, and a conditional leading-order estimate.
* [A separate missing-disk method](proof.md), with a uniform relative error below $0.532\%$ for missing radii less than $1/4$. This uses the full exterior mixed third-order increment function including its boundary trace. The order-four obstruction is for the relaxation to the two balances and the mixed-increment divergence equation.
* [Finite stochastic records](window.md), including an interval for realized dissipation and a strict low-frequency support obstruction from the stochastic dynamics.
* [Work log](log.md) and [scope of checks](check_output.txt).

## Distinction from previous results

[Valade, Bec and Thalabard](https://arxiv.org/html/2503.16294v1), in particular (7)–(10), already give both steady balances and a spectral-centroid description under scale separation. Our results use those balances, the gap between the squared lattice lengths 4 and 5, and a correction of the finite low spectrum when short spatial separations are missing. The two-sided threshold does not postulate ultraviolet scale separation. We calculate the injection centroid directly from the normalized lattice law specified in the question. The finite-resolution value in the problem is not an asymptotic input.

[Liu, Lu and Wang](https://arxiv.org/abs/2606.26788) study mixed third-order flux laws under weak anomalous dissipation hypotheses in a large-box regime. The box, forcing and damping in this calculation are fixed. The bounds are consistent with several possible decay laws. The indistinguishability examples for missing observations do not construct different stationary laws of the physical equation.

## Reproduction

Run from this folder with assertions enabled. The rational verifier needs standard Python only. The numerical check needs NumPy. The Lean check is optional in the Mathlib environment identified [here](lean-check.json).

    python3 -I -B threshold.py
    python3 -I -B direct.py
    lake env lean Bounds.lean

[Rational output](threshold.txt) and [numerical output](direct.txt) are included. The latter uses synthetic spectra with exact target balances up to floating-point rounding and numerical quadrature on the disk and its boundary. It does not simulate a turbulent stationary state. [Selected verification records](trace.jsonl) omit private data. OpenAI Codex assisted with analysis, writing, search and verification.
