# 1. What is assumed and what can be tested

The target is [YM-D5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D5/), three-dimensional pure SU(2) in the Wilson sequence of YM-D4. Fix one first-passage subsequence with $a_K\beta_K\to b>0$, at a fixed small coupling. Work in one centered infinite-volume component throughout. Center before taking products. All two-point functions below are connected.

## Label and normalization

Use $B$ for the limiting curvature bilinear denoted by $T$ in [YM3 II, labels](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L241-L256). Write the test insertion, associated stress and scalar as

$$
\mathcal T(H)=\tfrac12 B:H,\qquad
S_{ij}=\tfrac12\delta_{ij}\operatorname{tr}B-B_{ij}
=\mathcal T(\mathsf m_{ij}),\quad
\mathsf m_{ij}=\delta_{ij}I-e_ie_j^t-e_je_i^t,\qquad
E=\operatorname{tr}S=\mathcal T(I).
$$

Thus $D_i=\mathcal T(e_ie_i^t)=B_{ii}/2$, and $E=\sum_iD_i$. At cutoff, $D_i(f)$ is the centered $a_K^{-1}$ sum of plaquette actions normal to axis $i$ with the corresponding sampled test weights. The only channels used in the spectral test are the three $D_i$ and their sum. In particular the normalization of $S$ here is that of the [associated tensor](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L1286-L1291). A translation-normalized stress requires a separate identification.

## Hypotheses for the pair theorem

1. The separated Euclidean covariance $\sigma$ of these centered labels is $O(3)$ covariant and translation invariant. It is the Wick continuation of a tempered positive matrix spectral measure of a symmetric Lorentz tensor $S$ in 2+1 dimensions with signature $(+--)$, conserved on the spectrum. Assume forward support, no atom at zero momentum, and covariant mass-shell disintegration, including a possible nonzero light cone. More explicitly the shell densities relative to invariant shell measure and a positive mass measure transform by the tensor representation and its adjoint, with positive little-group invariant covariance at a representative. Spatial reflections are included. No mass gap or pole hypothesis is made.
2. For the ultraviolet conclusions assume the following restricted smeared hypothesis. Write $H_1=fH,H_2=hH$ for $H$ among the four diagonal labels above, with real radial bumps about two centers on a line in direction $n=(0,1,2)/\sqrt5$. For center separation in $[3d,4d]$, supports of radii strictly below $d$, and small $d$, suppose

$$
\left|b^2\sigma(H_1,H_2)-\tfrac32\iint f(x)h(y)
\operatorname{tr}[H K(x-y)H K(x-y)]\,dx\,dy\right|
\le e(d)\|f\|_\infty\|h\|_\infty,\qquad
K(z)=\frac{3\hat z\hat z^t-I}{4\pi |z|^3}.
$$

Here $e(d)\to0$. Only the quantitative refinements require $e(d)=O((\log(1/d))^{-\alpha})$ for some $\alpha>0$. This is a restriction of the tentative [YM3 II (E6)](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L492-L497) in its label formulation. Componentwise bounds also suffice by summing the nine terms for $I$ and enlarging $e$. No pointwise remainder is assumed.

The separate lattice descendant statement uses mixed-moment inputs spelled out in part 4. The status of the tentative manuscript and its underlying assumptions is unchanged. This argument does not deduce reconstruction, first passage, or stress normalization from the Wilson measure.
