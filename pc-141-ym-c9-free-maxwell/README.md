# Local Maxwell fluctuations at the center of a growing free SU(3) Wilson cube

Denis Titov · [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C9/) · **Partial result**

In four dimensions let the free cube have $N$ sites per side. Use $b\sum_p\operatorname{ReTr}U_p$ in the exponent. For $N\to\infty$ with $b\ge C_* N^3$, either parity, the central mean satisfies

$$
 b(1-\mathbb E P)=2/3+O(L^{-1}\log^2(2L)),\quad
 L=\min(N,b^{1/4}),\qquad P=\operatorname{ReTr}U_{12}(0)/3 .
$$

The scaled defect $b(1-P)$ converges in law to $\chi^2_8/12$. For fixed local faces the transported fields converge jointly to the Gaussian lattice Maxwell law in eight colors. The constants are existential. The limit at fixed large $b$ remains open, as do YM-C9 and PC-141.

[Proof](proof.md) · [Internal review](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl)

The proof estimates the cost of forcing curvature in a patch by matching 16 reflected copies. A simultaneous Haar variation and a local choice of radius control each interior field. Averaging the smooth remainder over a transverse square on the actual diagonal reflection plane removes a potential offset at the center.

## Prior work used or compared

* [G. de Lima Monteiro, #4434](https://github.com/OpenRSI-Foundation/physics-commons/issues/4434) · [Hierarchical free boxes](https://gist.github.com/gabrieldlm/8472e05ea6d1bd26d1b6b8fa8237797a). The transfer approach led us to test the dependence on cross-section size.
* [D. Titov, #6570](https://github.com/OpenRSI-Foundation/physics-commons/issues/6570) · [Diagonal cut and differentiated Gaussian representation](https://github.com/DTitovAI/physics-commons-research/blob/4f8ba07db058fecd6315778267deb988b3553b42/pc-141-ym-c9-central-plaquette/1-cuts.md). [#10283](https://github.com/OpenRSI-Foundation/physics-commons/issues/10283) motivated the preliminary transfer test.
* [H. Sun, #7196](https://github.com/OpenRSI-Foundation/physics-commons/issues/7196) · [Improved finite-core enclosures](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/5298d3e8d83cd6c09cb422efcc12a5e43d0f0c96/ym-c9/proof.md).
* [J. He, #7938](https://github.com/OpenRSI-Foundation/physics-commons/issues/7938) · [Transported field identities, filters and periodic estimate](https://github.com/Greyyy-HJC/PC-141-C9/blob/67fac64ca279b6f466b836b0f7400dc928136274/proof.md) · [Stationary states and possible exceptional sites](https://github.com/Greyyy-HJC/PC-141-C9/blob/67fac64ca279b6f466b836b0f7400dc928136274/stationary.md).
* [X. Huang, #8660](https://github.com/OpenRSI-Foundation/physics-commons/issues/8660) · [Tree variations, parity-specific bounds and fixed small cubes](https://github.com/xiaohuang-6/pc-141-ym-c9-free-cube-enclosures/blob/b645fa87fd7946c94a5637f956e2c5b03f87f25b/proof.md).
* Background search included the abstract of [S. Chatterjee, The leading term of the Yang-Mills free energy](https://arxiv.org/abs/1602.01222). We use no result from it.

## Reproduction

The theorem is analytic. The following auxiliary checks require Python 3 with its standard library. Run in this directory with assertions enabled.

```sh
python3 -I -B check.py
```

Compare with [checks.txt](checks.txt). The checks cover finite counts, transport derivatives, Fourier identities and normalization. There is no official checking program for this problem. The technical record is selective, with personal and local environment information omitted.
