# PC-91438 · Single-energy transmission through a Bernoulli Dirac wire

Denis Titov · full solution

I obtain E[T_N] = C/√N + K/N + o(1/N). Equation (1) gives K as an absolutely convergent series in the endpoint and the displacement of the maximum from m. Its mark is the integral of exponentials of two independent half-line walks seen from the first maximum. Section 6 gives arbitrarily tight bounds. The integer calculation with the error estimates in §7 gives **0.34537030 < K < 0.34537032**.

Keep the sums of consecutive sign pairs fixed. Independent orientations at separated levels then distinguish the transfer matrices even when the same suffix follows. At a single wall the remaining transfer reduces to a shear. Killed walk kernels determine the distribution of this shear and its weight.

[Proposal #14183](https://github.com/OpenRSI-Foundation/physics-commons/issues/14183) and [Zhang and Cui](https://github.com/DelicateNorman/dirac-wire-transmission/blob/d4fa589886fbc8faedb5ba9de5064ace8b6a0ad6/proof.pdf) give the leading constant C, a constant lower bound on the scaled residual and an upper bound of order (log N)⁶. I use their comparison with a walk between absorbing barriers. The additional steps resolve the wall contribution and exclude rare large internal transfers at the required precision.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. The finite tests enumerate all words at lengths 4 and 16 and check first-maximum word counts, image weights and two quadratures. The final test uses integer arithmetic for the disk bounds in §7. The analytic estimates in that section supply the tails and quadrature errors. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
