# PC-91454 · First spacings of the temporal Schmidt probabilities

Denis Titov · full solution

For every fixed positive i, I obtain N(λᵢ − λᵢ₊₁) → 4√3 D ≈ 43.65934 along even N, with D defined by the product in the proposal and at the start of the proof. This includes the requested first pair.

After centering by the median photon time, the convolution in the translation coordinate has a simple top band. Its curvature and the curvature of the early-time density give a harmonic oscillator. A variational comparison retains the common displacement of its lowest levels.

[Proposal #14234](https://github.com/OpenRSI-Foundation/physics-commons/issues/14234) and [Zhang and Cui](https://github.com/DelicateNorman/dicke-schmidt-gap/blob/4441a12f3198f10a6889d34dbb041d9b6cdcef5e/proof.pdf) give the leading level D and a counting law for a shrinking interval containing many levels. They propose the constant 4√3 D. I use their positive diagonal representation and obtain the actual individual spacings.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. The checks cover ordered gaps, overlaps, the early density, inverse covariance, translation curvature, the two product normalizations and a finite oscillator approximation. Rounding may vary with the platform. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
