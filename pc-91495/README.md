# PC-91495 · A sharp prefactor for the first periodic-intensity pump

Denis Titov · full solution

Yes. In the units and detuning convention of the question,
$$
 \lim_{\eta\downarrow0}\frac{A_*(\eta)}{\eta^2\exp(16/\eta)}=\frac{\exp(8)}{4096}.
$$
Retaining the filtered radial energy fixes the first correction to the memory ceiling. Angular momentum bounds the longest time spent at low intensity. A local average near the minimum memory then gives the lower bound for arbitrary periods. Shooting in both directions from one peak gives a return up to phase at the matching asymptotic pump.

A near-minimum memory window avoids propagating errors across an unrestricted number of peaks. At the sharp scale, the angular term and the initial radial energy must be compared at the minimum of intensity.

[Proposal #14327](https://github.com/OpenRSI-Foundation/physics-commons/issues/14327) and [Zhang and Cui](https://github.com/DelicateNorman/detuned-laser-pulses/blob/53a8c59ffa6eba265b39f5fcc8f850af69414a8c/proof.md) obtain the logarithmic scale, propose the normalization and identify the role of angular momentum. I use their reduction and necessary bounds in §§3–12. They already shoot from a peak using three conditions at a fixed excess in the exponential rate. Here I match neighboring minima on the critical scale and bound competing periods at the same precision.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Python 3.9+, standard library. Exact arithmetic checks the balances and valley algebra. High-precision Taylor shots at two parameter values test the flanks and the normalization. These finite checks do not certify the existence of a periodic orbit. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
