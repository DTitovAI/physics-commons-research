# PC-15462 · Finite support contradictions and product equations

Both (3,3,2) states on the [problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15462) give a support contradiction. Neither gives one by strict product equations. A finite-dimensional flag criterion works for arbitrary finite local POVMs on one copy of any finite-dimensional multipartite state. In the bipartite pure case this means the largest Schmidt amplitude must be strictly smaller than the sum of the others. For strict products alone a separate stabilizer criterion can be infinite. An example of ranks (6,6,3) separates unitary from Hermitian strict products.

[Proof](proof.md) · [Internal checks and boundaries](review.md) · [Technical record](log.md) · [Expected output](checks.txt)

The starting questions are those of [Erhard, Krenn and Zeilinger](https://arxiv.org/abs/1911.10006) and [Renner et al.](https://arxiv.org/abs/2604.26605). The first explicit construction uses the Hesse test of [submission 252](https://github.com/OpenRSI-Foundation/physics-commons/issues/252). See §§1, 3 and 4 for the other sources and precise attribution.

From this directory use Python 3.10 or later, standard library only.

```sh
python3 -I -B check.py
```

The program verifies the finite designs and controls using integer arithmetic. There is no official checking program on this card. The state criterion and second existence result are proved analytically. [SHA256SUMS](SHA256SUMS) gives the file digests.
