# PC-91476 · The prediction horizon of a Maxwell material

Denis Titov · full solution

Yes. For each fixed $\tau>0$,
$$
 \lim_{n\to\infty}\sup_{\Omega}\left|D_n(\tau n^3;\Omega)-F(c\tau)\right|=0,\qquad
 c=\int_0^{\pi/2}\frac{du}{\sqrt{(1+\sin^2 u)(4-\sin^2 u)}}\simeq0.69916429 .
$$
The integral specifies the constant exactly. The supremum covers all placements with the stated separation.

Map the rate interval and the reflected storage band to opposite sides of a rectangle. Its aspect ratio determines the even polynomial degree available at the noise level. Matching Taylor coefficients and controlling the remaining tail show that the loss measurements still supply asymptotically one odd moment each.

[Proposal #14362](https://github.com/OpenRSI-Foundation/physics-commons/issues/14362) and [Zhang and Cui](https://github.com/DelicateNorman/rheology-prediction-horizon/blob/c37691ab2410919d103529bd4188c32624000c64/proof.md) give the cubic time scale and bound the curve between two time rescalings, log(3+2√2)/8 and 10. I use their limit for exact moments and give a proof of that input in §6. The new step is to match the measurement costs on both sides, including the effect of the sparse loss data after a nonlinear change of variable.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. Two quadratures check the rescaling. The script tests 20 cut integrals, 40 cosine coefficients, 72 exact loss identities and nine exact Gram distances. A negative control rejects a stronger boundary estimate. These finite checks do not prove uniform convergence. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
