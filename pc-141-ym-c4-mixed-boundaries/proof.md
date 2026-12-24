# Three mixed-boundary ratios and a winding obstruction for 3D Wilson theory

Denis Titov · Independent researcher · Physics Commons [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/)

**Partial result.** Use the isotropic defining Wilson weight $\exp(b\sum_p\operatorname{ReTr}U_p)$ in three dimensions at unit spacing for $SU(2)$ or $SU(3)$. All lengths count edges. There are two conclusions. Only the first requires a hypothesis on partition functions.

## Theorem A. A sufficient finite test for every free-box limit

For a fixed $b$ with $b>0$, take an integer $s\ge3$. For a transverse square of side $2s$, independently make each direction an interval F or a circle P. Let $Z_A(d;\Sigma)$ be the partition function with that section and a third length $d$ of type $A$. Use normalized Haar measure and include all boundary squares. Put
$$
 p_s(\Sigma)=\frac{Z_F(s;\Sigma)Z_P(s;\Sigma)}{Z_F(2s;\Sigma)}-1.
$$
If for some $0<\rho\le1/25$
$$
 \max_{\Sigma\in\{\mathrm{FF},\mathrm{FP},\mathrm{PP}\}}p_s(\Sigma)\le\rho ,
$$
then every free rectangular exhaustion of the lattice has the same local limit, which agrees with that of periodic cubes. For a spatial plaquette $P=\operatorname{ReTr} U_p/N$ and every integer $t\ge1$, in that limit
$$
 0\le\operatorname{Cov}(P(0),P(te_0))\le e^{-m t},\qquad
 m=s^{-1}\log(1/(24\rho))>0 .
$$
In addition the physical transfer operator normalized by its largest eigenvalue has spectrum off the vacuum contained in $[0,e^{-m}]$ for any rectangular section with both lengths at least $2s$ and any of the boundary types.

[Part 1](1-test.md) uses the ratio to control both excited traces and free-end overlaps. A time doubling squares its defect. Lengthening a perpendicular direction costs a bounded factor because two of the three errors have favorable signs. [Part 2](2-limits.md) removes arbitrary free faces by an estimate on the more distant end of a slab. Only that distance has to dominate the transverse dimensions up to a fixed factor.

For a concrete check, $s=3$, $0<b\le1/200000$ passes for both groups. The denominator graph has at most $3\cdot6^2\cdot7=756$ faces. The two numerator face counts add to its face count. The ratio is at most $\exp(2bN\cdot756)$, so $p_s\le567/24433<1/25$ using $e^z\le1/(1-z)$ for $0\le z<1$. This elementary example lies at strong coupling.

## Theorem B. A scale restriction without the finite-test hypothesis

Take the spatial cylinder of circumference $L$ and free width $L$, in the vacuum obtained by letting the periodic time length tend to infinity. Let $f$ average the unnormalized traces of all $L+1$ straight loops winding once around the cylinder. For constants $c,c_0,C>0$ depending only on $N$, all sufficiently large $b$, $6\le L\le c_0\sqrt b$ and $t\ge1$,
$$
 \mathbb E f=0,\qquad
 \mathbb E[\overline{f(0)}f(t)]\ge (c/\sqrt b)(1-C/\sqrt b)^t .
$$
In the winding sector the largest normalized transfer eigenvalue is at least $1-C/\sqrt b$. Consequently **any** $s$ passing Theorem A at sufficiently large $b$ satisfies $s\ge c_*\sqrt b$ for some $c_*>0$.

[Part 3](3-paths.md) estimates averaged paths on finite cylinders. [Part 4](4-winding.md) uses a field-dependent Haar-preserving variation to keep the winding trial from losing too much norm. The obstruction comes from a charged sector of the trace, whereas the plaquette in YM-C4 is neutral.

## Scope and prior work

The missing step is to establish a passing scale $s(b)$ for every sufficiently large $b$ for at least one group, or to bound the neutral channel by another argument. Theorem B gives a necessary scale for this test only. There is no weak-coupling threshold, continuum limit or four-dimensional mass-gap claim here.

The guiding periodic argument is [A. Francescato, sections 2–4](https://hexagonmath.org/pdf/2612.03348v1), including the account there of the OpenAI purity argument and the Sussman–Alpöge directional criterion. See also [T. Grover](https://arxiv.org/abs/2611.07400), the [rStation rectangle result](https://rstation.ai/problems/yang_mills/papers/4), and [Francescato on a scale-dependent hypothesis](https://hexagonmath.org/2612.02333v3). These are sources of motivation. No numerical seed, unreviewed proof or comparison between couplings from them is assumed. The parameter here multiplies the unnormalized real trace.

Related Physics Commons work includes [Yu on periodic transfer](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770), [Monteiro on free ends](https://github.com/OpenRSI-Foundation/physics-commons/issues/4434), and my [periodic spectral estimate](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) and [free-cube bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/6570). The additional ingredients here are the joint ratio with an open time direction, its closure under transverse enlargement and the estimate uniform in the shorter end. For the second theorem see the specific path and variation antecedents in [part 3](3-paths.md) and the [Gaussian feature argument](https://github.com/DTitovAI/physics-commons-research/blob/fd768724ae33cbd73f343e6f6b1acc8ca239a9d7/pc-141-ym-c6-plaquette-window/1-reflection.md).

[Checks and limitations](audit.md) · [Reproduction](README.md)
