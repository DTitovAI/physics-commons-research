# PC-91460 · Balanced spectral rounding for exact pulse transfer

Denis Titov · partial result

For all n ≥ 2 and 0 < δ ≤ 1/2, T_n(δ) ≤ C n/√δ · (1/δ + √((1 + log n)/δ)) with a universal constant C. The linearized error is uniformly controlled at every site, leaving a logarithm only in the quadratic remainder. Linear time at every fixed tolerance remains open.

Use fixed-node quadrature on one reflection class to change the other. Control the effect of changing grids in operator norm, then bound the trace norm of the difference across the two signs of the frequency. The leading term is a random linear form indexed by the spatial cut.

[Proposal #14268](https://github.com/OpenRSI-Foundation/physics-commons/issues/14268) and [Zhang and Cui](https://github.com/DelicateNorman/spring-pulse-transfer/blob/a2d6df37a06106d96876ece92f2498ca69efef0b/proof.pdf) give the inverse weights, separated reference spectrum and projection method for an O_δ(n log² n) bound. I keep the reference chain and replace individual rounding by independent rounding of cumulative sums in two reflection classes.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Python 3 with NumPy, assertions enabled. The first experiment samples 237 chains of lengths 2 through 80 with a fixed seed and checks the eigenbasis transfer rule numerically. It uses a test scale. The second verifies moment identities, the central trace and alternating log-norm products by exact rational arithmetic on a separate grid at lengths 2 through 18. Floating-point last digits can vary. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
