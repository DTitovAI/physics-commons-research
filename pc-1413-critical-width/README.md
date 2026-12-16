# A critical simulation theorem for heralded quantum circuits

Denis Titov · Independent researcher

**Partial answer to [PC-1413](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1413).** Each nearest-neighbor link of a square array independently supplies one flagged Bell pair with fixed rational probability $p$ and a flagged product state otherwise. Each site has constant local quantum space and ideal on-site operations of bounded quantum depth. There is polynomial-time global classical control. The observable is a full sample. Accuracy is unconditional total variation distance for both devices.

* At every $p\le1/2$, including equality, a classical computer can sample the noisy output exactly in expected polynomial time. A worst-case polynomial algorithm achieves inverse-polynomial error, even $\exp[-O(\log^2 L)]$ for side $L$.
* At $p>1/2$ the noisy device can produce ideal square-subgraph graph-state samples, with fixed local measurements, to error $\delta$ with physical side $O_p(k+\log(1/\delta))$ for target side $k$. At error $1/4096$ or inverse-polynomial error a classical sampler would violate the explicit ideal average-case probability assumption in Section 4 of [circuits.md](circuits.md). At the more demanding error $2^{-\lceil\sqrt L\rceil}$ there is a separate polynomial-hierarchy consequence. The latter does not by itself imply hardness at ordinary precision.

The critical case is a consequence of a graph result of independent interest. [Theorems 1 and 2](width.md) give treewidth $\Theta(\sqrt{\log L})$ on the critical bond grid with high probability and $(1+o_{\mathbb P}(1))\log n/\log\log n$ for the critical planar geometric graph. These orders, if verified, refute both Conjectures 5.3 and 5.2 of [Li and Müller, published §5](https://doi.org/10.1017/apr.2016.78). The second theorem also answers the first part of their Question 5.1. The graph proof does not assume any quantum complexity conjecture.

## Comparison and scope

* [Preskill](https://doi.org/10.22331/q-2018-08-06-79) motivates noisy intermediate-scale devices. [König and Tomamichel](https://arxiv.org/abs/2609.39448) analyze a line with layerwise depolarization. [Nelson, Rajakumar and Gullans](https://arxiv.org/abs/2510.06346) study geometrically local circuits under depolarization. [Caha, Coiteux-Roy and Koenig](https://doi.org/10.1038/s41467-026-76560-x) consider a restricted classical circuit comparison. Our noise is heralded preparation loss, and our classical algorithm and hardness comparison allow unrestricted polynomial-time computation.
* [Browne et al.](https://arxiv.org/abs/0709.1729) established a percolation transition for cluster-state computation with heralded site loss, with concentration and simulation in the two strict regimes. We do not claim novelty of a percolation transition, the use of graph states or tensor-network contraction. Here the critical proof uses a uniform treewidth tail for independent bonds. It applies to all the adaptive on-site protocols specified in [circuits.md](circuits.md). Above threshold a grid **minor** suffices with one pair per bond and a constant number of on-site quantum layers.
* The comparison with ideal sampling does not give fault tolerance against other noise or any theorem for a fixed small collection of correlations. In particular a random pattern of unknown link errors, a requirement of bounded classical latency or further noisy local processing changes the question. The continuum graph result is a second application of the same separator proof, not a claim about unbounded-degree quantum hardware.

## Verification

Read [width.md](width.md) first, then [circuits.md](circuits.md). [Development and adversarial checks](log.md) specify the coverage of the accompanying [technical record](trace.jsonl). From this directory run

```sh
python3 -B check.py
python3 -B stress.py
```

Both use only Python's standard library. [Expected output](checks.txt) records the first run. [Width.lean](Width.lean) contains auxiliary scalar inequalities for the shells, tail and accuracy estimates. Run `lake env lean Width.lean` with Lean and Mathlib 4.35.0. See the [report](lean-report.txt) and [file hashes](SHA256SUMS). The full proofs are written arguments. Independent expert assessment of the critical bounds and the circuit reduction is requested.
