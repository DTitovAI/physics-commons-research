# PC-9264 · Failure of the full dyadic logarithmic scale

For every positive logarithmic weight exponent and every summation index other than two, smooth periodic Euler flows with equal initial norms have unbounded final norms as a family. At index two all weak solutions as on the card satisfy a bound up to squared Fourier exponent two. The proof combines plateau shears, active velocity stability and a periodic transport estimate.

[Proof and references](proof.md) · [Internal checks](review.md) · [Method record](log.md) · [Finite output](checks.txt)

The [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9264) specifies the norm. The starting point is [Ciampa, Crippa and Spirito](https://arxiv.org/abs/2402.07622). See also [Huysmans and Said](https://arxiv.org/abs/2402.11642) and [Brué et al.](https://arxiv.org/abs/2607.13751). The paper links and related submission are discussed in §7.

Run in this directory with Python 3.10 or later, standard library only.

```sh
python3 -I -B check.py
```

The script checks finite arithmetic. There is no official program for this card. Compare the full output with [checks.txt](checks.txt). The main argument is analytical. [SHA256SUMS](SHA256SUMS) lists the file digests.
