# PC-91448 · The joint dilute correction for a voltage-limited electron pulse

Denis Titov · full solution

Yes. For every such joint sequence,
$$
 \lim\frac{H_q(\rho/q)-2\rho^2}{\rho^3}=4\sqrt{3}-\frac{64}{3\pi}.
$$
A smoothed logarithm of the harmonic extension counts the charge by degree. Low zeros are simple in the rescaled limit. All other source mass costs extra height. Summing tests of the voltage cap before estimating the projection error recovers the inverse-square interaction between those zeros. The resulting lower bound matches the construction of Zhang and Cui.

The low zeros are located by compactness near a single Blaschke factor. The remaining argument keeps the cross term of the harmonic map until the lower bound has the required order. The argument does not need a minimizer.

[Proposal #14112](https://github.com/OpenRSI-Foundation/physics-commons/issues/14112) and [Zhang and Cui](https://github.com/DelicateNorman/confined-electron-pulses/blob/b1f1c59791683439c04188be0720748848ad33f7/proof.pdf) give the proposed constant, the two iterated limits and the joint upper construction (§14). I use that construction, their projection identity (26) and parts of their cross-term and exterior calculation in §13. The issue is how to get the matching lower estimate for unit-modulus, finite-charge competitors along an arbitrary diagonal.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Python 3.9+ with NumPy. The finite tests include signed degree, flux with and without the cross term, ordered-neighbor estimates, scale comparisons and the continuum constants. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
