# A square-root energy scale and full coarse momentum coverage for the SU(3) Wilson model

**PC-141 · [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/) · Partial result for expert review**

On a four-dimensional isotropic periodic hypercube of even side, use defining SU(3) with Wilson weight $\exp(b\sum_p\operatorname{ReTr}U_p)$, equivalently $\beta_W=3b$. Work in lattice units in **any** direct local weak limit as the side tends to infinity at fixed $b$. Use the site-reflected Hilbert space of physical observables with positive transfer $T=e^{-H}$. Split by charge conjugation, the linear involution induced by conjugating the links. Neither simplicity of the stationary space nor selection of a pure component is assumed.

## Theorem

There are absolute $A,\eta>0$ and $R_*>0$ with the following property. Let $R$ be dyadic with $R_*\le R\le\sqrt b$. In **each** charge parity there is a real gauge-invariant slice function $f$ supported in a box of diameter $O(R)$ such that, for all integers $q\ge16R$ and all finite coefficient families on $\mathbb Z^3$,
$$
 \left\|1_{(0,A/R]}(H)\sum_z c_z[\tau_{qz}f]\right\|^2
 \ \ge\ \eta\sum_z|c_z|^2 .
$$
Here $\tau$ is spatial translation. The zero endpoint is excluded **even if the vacuum is not simple**. In particular for all sufficiently large $b$ the band
$$
                        0<H\le 2A b^{-1/2}
$$
has infinite rank in both sectors. For translations by $16R$ with $R$ the largest dyadic integer at most $\sqrt b$, the projected measures dominate $\eta$ times normalized Haar on the entire coarse torus. A separate choice of $R$ gives full coverage at order $b^{-1/3}$ on the grid of [Huai-Ming Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684).

**Rectangular loop estimate.** In the same class of limits, for all large $b$ and all integer $m,n\ge1$, with $w=\mathbb E\operatorname{ReTr}U_{m\times n}/3$,
$$
 c(m+n)/b\le-\log w\le C((m+n)/b+mn/b^2).
$$
Thus $1-w$ has order $\min(1,(m+n)/b)$ uniformly. This also excludes an unrenormalized nonzero pure-area scaling limit for all fixed aspect ratios and sizes in this class. See section 2.5 for the precise quantifiers and the relationship to the question following (5.2) in [Chatterjee](https://arxiv.org/pdf/1803.01950).

## Proof

1. [Transfer and Gaussian comparison](1-transfer.md). Delete chosen factors in one link reflection. Completing a Gaussian square charges the one-step loss to a conditional variance that adds over disjoint supports.
2. [Two-scale paths and rectangular loops](2-rectangles.md). First spread a line over paths of width comparable with its length. Then use width of order the square root of its length, with the first estimate controlling the long thin rectangles.
3. [Interpolating the transverse frame](3-frame.md). Parallel transport between successively finer grids. The inherited difference contracts by one half per scale. The field change has bounded average quadratic cost up to $R=\sqrt b$.
4. [Two trial observables](4-trials.md). Combine staggered square loops with a family of connecting paths. Prove an upper energy cost and a lower conditional variance for the same smoothed functions.
5. [Subtracting the stationary space and cutting off high energies](5-band.md). Both quadratic estimates hold for arbitrary finite superpositions. This proves the theorem and gives the interpretation on the two grids.

## Scope

The result improves the asymptotic upper scale in issue 4684 and its joint coverage guarantee. No numerical improvement of its explicit constants at any specified finite $b$ is claimed. There is no positive lower bound on the gap here. Existence of a specified pure limit with simple vacuum and a positive gap at every sufficiently large fixed $b$ remains open. In particular no continuum mass gap or confinement theorem is claimed.

[Attribution, comparisons and checks](README.md) · [Limitations and internal audit](audit.md)
