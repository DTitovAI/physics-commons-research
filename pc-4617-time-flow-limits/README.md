# PC-4617 · When two renormalizations of the stochastic cat agree

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004617/) · [Proof](proof.md) · [Internal review](review.md)

**Proposed full solution in a common setting.** We integrate out earlier times, intermediate rows and unresolved modes of the multiscale Arnold cat with independent Gaussian kicks. We compare this discrete time blocking with the cutoff flow on identical fixed modes.

Let $\lambda=(3+\sqrt 5)/2$, depth $N$, kick standard deviation $\sigma_N>0$ and dyadic observation lag $L_N\ge2$. All sampled rows converge jointly to independent Haar exactly when
$$
 \sigma_N\lambda^{N+2+(L_N-2)2^N}\longrightarrow\infty.
$$
Time first always gives this limit. Cutoff first gives it at all sufficiently large fixed dyadic lags precisely for $\max(0,\log(1/\sigma_N))=O(2^N)$. Selecting the original unit-step flow fixed point requires the stronger $\sigma_N\lambda^N\to\infty$. We also give a boundary distribution and a counterexample with opposite iterated predictions.

Run `python3 -I -B check.py` with Python 3.9 or later. [Code](check.py) · [Expected output](checks.txt) · [Log](log.md) · [Selected technical events](trace.jsonl) · [Digests](SHA256SUMS). There is no official checking program. The finite tests are internal.
