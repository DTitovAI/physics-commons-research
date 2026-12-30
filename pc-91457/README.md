# PC-91457 · A controllable point trap on the infinite hopping chain

Denis Titov · full solution

No. In fact
$$
 \lim_{d\to\infty}d(P_d^*-1/4)=+\infty.
$$
For every fixed $C>0$ and all sufficiently large $d$, there is a deterministic bounded nonnegative rate giving absorption above $1/4+C/d$. The rate can depend on $d$ and $C$. This settles the finite-limit question without determining the sharp divergence rate.

Choose a complex source on a finite interval in reciprocal time. A family of finite exponential sums gives arbitrarily large integrated gain. A second oscillation redistributes the work to make it positive pointwise. Averaging then realizes the desired field with a real passive trap.

[Proposal #14253](https://github.com/OpenRSI-Foundation/physics-commons/issues/14253) and [Zhang and Cui](https://github.com/DelicateNorman/tunable-point-trap/blob/7bde517ee1bb019d93c04a6cb9f536e8f52644ee/proof.pdf) give a gain of at least 0.02257/d and an upper bound of order (log d)/d above one quarter. I use their matched solution and reciprocal time coordinate. The new construction makes the first-order gain exceed any fixed constant for all sufficiently large distances.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. Angular quadrature, spectral integrals, fractional sidebands and harmonic cancellations are checked. Reversing the correction sign breaks the cancellation. Exact rational tests verify the finite projection gains for five probe counts. These are diagnostics of proof steps. They do not measure the optimal absorption on a simulated chain. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
