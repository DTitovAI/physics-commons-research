# PC-91458 · Eventual monotonicity of the optimal magnetic stripe count at every fixed period

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91458 · Is the optimal magnetic stripe count eventually monotone in the reverse pinning budget?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91458) · [Proposal #14257](https://github.com/OpenRSI-Foundation/physics-commons/issues/14257) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/magnetic-wall-stripes/blob/b9b69e480f4f86bc0dafbaa01926094c1bb67012/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes. For every fixed $a>0$, decreasing the reverse budget can only increase or preserve the number of optimal positive stripes once that budget is sufficiently small. For every sufficiently large $m$ there is exactly one transition between $m$ and $m+1$, with count $m$ at the transition itself.

I compare transitions through two sets of Fourier moments. The contact equation comes from the zero residues of the dual elliptic function. The switch equation uses a finite Blaschke product built from the step profile. In a norm controlling both sets, the two limiting coefficients are $\operatorname{sech}(ak)$ for each $k\ge 1$. Relative error estimates and control of the tails rule out arbitrarily close repeated transitions.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

36 reflected configurations test the divisor expansions and the cotangent identity. Six finite Blaschke products test the switch moments, factorization and derivative. These are consistency tests. The mathematical conclusion rests on the proof. The catalogue lists expert review and provides no automatic checker.
