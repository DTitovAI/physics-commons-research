# PC-9147 · Green-kernel transport on compact manifolds

**Proposed full solution to [the local-density question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009147/).** On every connected closed smooth Riemannian manifold of dimension $d\ge3$, for every probability density in $L^{2-2/d}$, the ordered-pair correlation term divided by $N^{2-2/d}$ tends to
$$
 -C_d\int_M\rho^{2-2/d}\,dV.
$$
Here $C_d$ is the Euclidean constant for the fundamental solution of the negative Laplacian. No numerical determination of this constant is claimed.

The main Euclidean input is [Cotar and Petrache, Theorem 1.1](https://arxiv.org/abs/1706.06008). A smooth random thinning compares a stationary process in tangent space with Euclidean transport. The lower bound then uses the manifold heat kernel and a random volume root. The upper construction has exactly the prescribed marginal and count for each $N$.

- [Proof](proof.md) · [Internal review](review.md)
- [Work record](log.md) · [Selected technical events](trace.jsonl)
- Run `python3 -I -B check.py` using Python 3.10 or later. [Source](check.py) · [Output](checks.txt) · [Checksums](SHA256SUMS)

All computations are finite consistency tests. The limiting argument requires expert review.
