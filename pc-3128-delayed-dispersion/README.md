# PC‑3128 · Backward particle dispersion from delayed mixing

Denis Titov, Independent researcher (DTitovAI) · 12 December 2026 · With OpenAI Codex

**Written partial result for mathematical review.** The [main proof](delayed.md) gives smooth Navier–Stokes flows on the unit three-torus with uniformly bounded velocity, one smooth nonzero forcing and varying smooth initial data. At almost every fixed endpoint, a single sequence gives an explicit non-Dirac limit for the entire backward tracer path. The limiting displacement for a sine profile, from time 1 back to time 1/4, has a random part on an interval of length 1/2 with variance 1/32. Dissipation occurs at an interior time. The official common-initial-datum requirement remains open.

### How to check the central claim

1. In [delayed.md](delayed.md), check the data in §2 and the opposite exponential margins in §3. The transverse velocity goes to zero but can shift the phase of a finer longitudinal pattern by many periods.
2. In §4 only one Gaussian coordinate is integrated out. This gives mixing at fixed endpoints. §§5–7 separate evaluation of the deterministic fluid from the actual random tracer and derive the common path law and dissipation.
3. [A finite test](finite.md) supplies conservative finite parameters and a Fourier separation from a point mass. [The threshold note](threshold.md) shows sharpness of the transverse speed scale as a sufficient condition and explains the obstruction for a common smooth start. [The moving-transverse proof](transverse.md) supplies that sufficient condition at equal diffusivities.
4. [Scope and sources](context.md) distinguish this construction from the broader interpretation. [The moment corollary](transfer.md) is an application of the same switch to initial-data prediction.

### Auxiliary shear results

[Basic shears](proof.md) isolate a quantifier trap. [Local rigidity](local.md) uses a weighted blow-up at selected centers, used again in the moving-transverse proof. [Critical frequency window](critical-window.md) gives a sharp logarithmic inverse law. [Two-wave optimization](two-waves.md) finds exact extremizing radii in a stated range. These supplements are independent of the positive construction.

### Local verification

Run from this directory with ordinary Python 3, assertions enabled.

    python3 -I -B delay_check.py
    python3 -I -B check.py
    python3 -I -B inverse_check.py

The first script checks rational bounds and finite polynomial cancellations. The second checks circle moments and conditional variances. The third checks a rational enclosure for a two-wave example and numerical support lines. Outputs are in [delay.txt](delay.txt), [moments.txt](moments.txt) and [inverse.txt](inverse.txt). The auxiliary [Bounds.lean](Bounds.lean) was run with Mathlib using the version in [lean-check.json](lean-check.json), via lake env lean with the absolute source path in a configured Mathlib checkout. Neither the limiting argument nor the PDE is formalized there.

[Verification status](check_output.txt) · [Research log](log.md) · [Selected action and output record](trace.jsonl)
