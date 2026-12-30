# PC-91461 · The probability of no detection at a perfectly absorbed Fermi edge

Denis Titov · full solution

Let $a e^a=4T$, $a>0$, $b=3/2-\log(2/\pi)$ and $D_*=(1-\log(2/\pi))^2+1$. For the switched detector I obtain
$$
 S(T)\sim C_* a^{-1/6}\exp\!\left[-2T+\frac4{\pi^2}(a^3/3+ba^2+D_*a)\right],\qquad 0<C_*<\infty .
$$
This recovers the earlier limit $4[(1+\log(2\pi))^2+1]/\pi^2$. The new assertion includes the logarithmic factor and existence of the limiting prefactor. Its numerical value is left undetermined.

Differentiate with respect to interval length to determine the boundary pressure of the tilted ensemble. Expand the integrated response uniformly across a growing frequency window. The quadratic term then cancels a divergent energy, leaving a convergent additive constant in the logarithm.

[Proposal #14271](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271) and [Zhang and Cui](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf) give the stationary comparison and an O(log T) remainder. [Zhang and Cui’s supplement II](https://github.com/DelicateNorman/fermi-edge-power/blob/58d38b35aacfe5f3ea4f9e3cc1b67e116a5cbf0f/proof.md) already determines the requested limit with an o(log T) remainder after extracting that term. I use both works. The additional claim is convergence after normalization at the multiplicative scale.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. Three finite circles test the weighted loop identity, including rejection of a reversed sign. Dilation is also tested independently on the line. A subtracted integral checks the coefficient. These diagnostics do not establish the limiting error estimates. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
