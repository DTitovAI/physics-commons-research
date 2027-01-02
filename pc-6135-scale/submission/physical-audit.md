# Scope and attempts to falsify the shifted-potential theorem

## What is being proposed

The [written question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135) asks for explicit sufficient conditions on a family of physically relevant smooth interactions beyond the previous restricted classes, allowing dimension two or three. The proposed answer takes the planar option. [The theorem](physical.md) addresses the following quantifiers.

* Specify the potential before finding the spacing. Equations (20) and (21) test only the input. The radial shape and binding assumptions are verified in §§2 and 4. Inequality (22) gives a uniform linear lower energy bound.
* Take any sequence of exact free minimizers with particle counts tending to infinity. No boundary, lattice or separation is imposed. The lattice patches are used only for the upper bound. Equations (22) and (25) together with §4 give the particle centers, subsequence, local weak convergence at original scale, nonzero locally finite limit and full rank-two translation group. The same proof covers excess $o(N)$.
* The physical example is the full Lennard–Jones–Gauss formula, [Engel and Trebin (2007), eq. (1)](https://arxiv.org/pdf/0705.0213), with actual parameter values of their survey. Its two-particle radial minimum need not coincide with the bulk spacing. The theorem covers a band of the simple-crystal regime. The paper's simulation protocol and its predictions elsewhere are outside this proof.
* The additional $-c/r^3$ has an independent physical motivation. Averaging two synchronous dipoles rotating in a plane at fixed separation gives an angular factor $1-3\langle\cos^2\theta\rangle=-1/2$, as in [Dynamics of cluster formation in driven dipolar colloids dispersed on a monolayer, eq. (23)](https://arxiv.org/pdf/1212.1338). We use just this static effective term. Nothing is proved here about synchronization or a driven system. The combined family (21) is our mathematical extension. No source is claimed to have measured that whole law.
* The [registered formal target](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-006135/instruction.md) isolates the unmodified planar 12–6 potential. Our written proof addresses the family question, and the [checker output](../check_output.txt) records that no Lean module was submitted. The two new interval runs share the same interpolation code. External verification remains outstanding.

## What is new relative to the sources used

1. [Sun and Hu](https://github.com/feixukeji/lennard-jones-crystallization) cover the two-power model at all planar exponents above the summability threshold. The pressure-normalized Gaussian inequality is an input. The [earlier proof](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md) gives another derivation and the field argument adapted here. The [earlier engine](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py) constructs the interpolation matrix and enclosures for the new data. The new part is the uniform comparison for a Gaussian shifted in **ordinary distance**, including its nonzero values and forces at all lattice shells.
2. For $\epsilon>0$ even (20) cannot be an absolutely convergent Laplace mixture in squared distance. Such a mixture is holomorphic in the right half-plane and bounded on each vertical line $\Re s=x>0$ by the total variation integral against $e^{-xt}$. On that line the modulus of the shifted term without its coefficient is
   $$
        \exp(-25x-25R^2+50R\Re\sqrt{x+i y}),
   $$
   unbounded as $|y|\to\infty$. Equality on the positive axis would extend by holomorphic uniqueness using the principal square root. The algebraic tails stay bounded on the line. This excludes the absolute-mixture test of [#12139](https://github.com/OpenRSI-Foundation/physics-commons/issues/12139) and the explicit Gaussian perturbation family of [Chen, Theorem 4](https://github.com/bochencs/pc6135-planar-mie-and-perturbed-lj-crystallization/blob/e04958bd19fb1d62fa023da91639ced82e5119e1/PROOF.md). The shift is also nonzero outside the support allowed by (15).
3. For (20) alone, [#15269, Theorem 1](https://github.com/DTitovAI/physics-commons-research/blob/510783b67836b3a8a10f4f0dd1456375f33314e5/pc-6135-transport/proof.md) already implies local order at sufficiently small unspecified depth. This overlap matters. At $\epsilon=.1$ the perturbation has second derivative $5$ in distance at $R$. In the weighted norm of that theorem with power $s>2$ its size is at least $5(1+1.11)^4>99$. We give an explicit guarantee at this depth. That number alone would not logically disprove a qualitative smallness test.
4. To separate conditions on **one law**, take $R=1.13$, $\epsilon=c=.1$, $a=0$ in (21). The vertical-line argument still applies. The three distinct singular powers at zero cannot be matched by two powers plus a bounded perturbation or by a bounded Morse core. This excludes direct membership in the weighted perturbation tests in [#12174](https://github.com/DTitovAI/physics-commons-research/blob/0a1ad404c16f77faa5c1e1d8cf71deed0289f7a4/pc-6135-endpoint/proof.md) and #15269, Theorem 1. The inverse cube also fails the strict decay exponent above three in [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981). The example is selected before determining the minimizing spacing. This comparison concerns published sufficient conditions, with no claim that other methods cannot be extended. The [companion audit](audit.md) addresses the additional classes.
5. The priority search included the public catalogue and available open and closed submission texts for PC-6135 and shifted Gaussian terms. The mathematical literature search included the shifted model and the unrestricted planar energy problem. The comparisons above make no claim of exhaustive priority.

## A check outside the proposed band

Here is a rigorous obstruction to extending a *triangular energy bound* to the entire model. Use the uncut formula at $(R,\epsilon)=(1.4,1.1)$, one of the parameter choices in [Engel and Trebin, Fig. 1](https://arxiv.org/pdf/0705.0213). The energy per site of the square lattice of spacing one is below $-4.6$. For every spacing $d>0$ the energy per site of a triangular lattice is above $-4.5$. The comparison does not identify a global minimizer or rule out other periodic local limits.

For the square keep just the four sites at 1 and the four at $\sqrt2$, all remaining interactions being negative. Dropping the first Gaussian and using $\sqrt2-1.4<.015$ at the second shell gives an upper bound
$$
 -2+2(1/64-2/8)-2.2(1-25\cdot.015^2)<-4.6 .
$$
For the triangular competitor put $G(r)=e^{-25(r-1.4)^2}$. Then $r^4G(r)\le1.5^4$ by the logarithmic derivative beyond $1.5$. Therefore
$$
 e_V(d)\ge \tfrac12 Z_{12}d^{-12}-Z_6d^{-6}-.55\cdot16\cdot1.5^4 d^{-4}.
$$
Use this bound for $d\le.65$ after multiplying by $d^{12}$, and drop its positive term for $d\ge2$.

On $[.65,2]$ the terms with $n\ge25$ satisfy $G(d\sqrt n)\le e^{-3n}$ since $25(.65-1.4/5)^2>3$. Their sum is bounded by $16\sum_{n\ge25}n e^{-3n}<10^{-25}$. On each closed interval $[l,u]$ use $u$ in the positive inverse power and $l$ in the negative one. For each included shell take a lower bound $y$ on the distance from $1.4$ to $[l\sqrt n,u\sqrt n]$. Then $G\le(1+25y^2/32)^{-32}$. Square-root endpoints use integer square roots. [independent.py](independent.py) verifies the strict lower bound by bisection with rational arithmetic. It reports [32 closed intervals](independent.txt). This test is independent of the Fourier interpolation library.

## What to inspect first

* The full pressure of the shifted profile is needed to recover zero Fourier value at the origin. Dropping all post-first-shell forces gives the wrong sign, as shown in [the lemma](shifted.md). Dropping the whole Gaussian pressure at depth $.1$ also predicts a spacing in a disjoint interval.
* [Review #19666](https://github.com/OpenRSI-Foundation/physics-commons/issues/19666) and the [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19194#issuecomment-8297423828) identify an erroneous extra derivative term in the old input. The [new check](shifted.md) in §4 tests the contact jets before using curvature and rejects the old input.
* The program covers both free parameters by closed boxes, and credits a curvature argument only after checking every intervening cell up to a double contact. The tails and limiting geometry are analytic parts of the proof.
* In the alternative geometric proof select one fixed shifted center from a positive measure *after* summable subsequence extraction. No uniform lower bound in the mass $m$ as $m\downarrow0$ is used. At $m=0$ the separate [direct theorem](robust.md) applies.
