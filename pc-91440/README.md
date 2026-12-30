# PC-91440 · Strict increase of the irreversibility loss at arbitrary sampling spacings

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91440 · Does a longer sampling interval always hide more irreversibility in a trapped active particle?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91440) · [Proposal #14205](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/sampled-active-irreversibility/blob/5b014a985f5edaae74c0d16f7865587d4f9b3452/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes. I obtain $C'(h)>0$ for every $h>0$, giving strict ordering for all $0<h_1<h_2$.

A Laplace transform identifies the loss with a difference of intercepts of slope-normalized harmonic profiles. A symmetric kernel yields the derivative test. The short and long spacing arguments are analytic. In between, a finite comparison checks whole intervals of $\sqrt h$ using a nonnegative trial vector, explicit grid and tail errors, and a row inequality after the trial solve.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 standard library and a C++17 compiler using IEEE binary64. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The driver brackets the Legendre data by rational arithmetic and runs the [finite comparison](enclose.cpp). The recorded run covers 2988 intervals from 19/64 to 6. Its explicit error bounds are part of the argument. The catalogue lists expert review and provides no automatic checker.
