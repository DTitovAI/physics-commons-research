# YM-C2. A longer logarithmic regime and a conditional area estimate for three-dimensional SU(2)

**Scope.** Partial result. Work at fixed unit spacing with the isotropic defining Wilson action, one copy of every unoriented square, product probability Haar measure and density proportional to
$\exp(b\sum_p\operatorname{ReTr}U_p)$. In the formulas below $\beta=2b=\beta_W$ multiplies the half trace. For any coordinate rectangle write $W=\operatorname{ReTr}U_{\partial(R,T)}/2$, $P=2(R+T)$ and $m=\min(R,T)$. We address [the C2 statement](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/) for positive integer sides, including unbounded aspect ratios and all free-box subsequential limits.

## Unconditional theorem

There is an absolute finite C such that for $\beta\ge1$ every such limit satisfies
$$
 |\mu W|\le
 \exp\left[-\frac P\beta\left\{\frac{3}{4\pi}
                 \log\min(m,\beta^{2/7})-C\right\}\right].
$$
The distance in total variation of the one-rectangle holonomy law to probability Haar is at most 27 times this bound. The result holds also for infinite-volume Wilson Gibbs specifications. For example, for fixed R, with $-\log 0=+\infty$, this gives
$$
 \liminf_{T\to\infty}-T^{-1}\log|\mu W(R,T)|
 \ \ge\ \frac2\beta\left\{\frac3{4\pi}\log\min(R,\beta^{2/7})-C\right\}.
$$
The right hand side saturates as R increases at fixed coupling.

[Huai-Ming Yu, contribution 4731](https://github.com/OpenRSI-Foundation/physics-commons/issues/4731) uses the symbol b for our $\beta$ and obtains the cutoff $\beta^{1/4}$ in the logarithmic estimate. See the [fixed version of the proof](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C2/proof.md). This is a comparison of growing terms up to absolute additive constants. At $m\ge\beta^{2/7}$ the new leading coefficient of $\log\beta$ inside the braces is $3/(14\pi)$ as against $3/(16\pi)$. No uniform improvement of all finite numerical bounds follows. The crossover can depend on the constants. A logarithmic lower bound on the static exponent, even if unsaturated, would still fall short of linear growth.

- [Part 1](1-cell.md) gives a cell comparison with common bulk normalization and surface-order errors. It uses an adapted forest, a triangular set of plaquettes and cancellation of an odd cubic in small charts.
- [Part 2](2-tails.md) sums the minimum energies of cells. The powers of temperature for interior face links cancel by counting them in two different ways. An adaptive band accommodates arbitrary pinned data in the extension lemma of Yu.
- [Part 3](3-loops.md) applies the frozen-plane variation of Yu to a minimized frame cost. Comparison to the fillings is done pointwise after the conditional estimate. Choosing the forest axis along the side of the rectangle is essential to the power count. Equations (12)–(14) complete the proof.

## Separate conditional theorem

At any fixed $b>0$, suppose the three **ordinary** partition ratios in (15) of [part 4](4-flux.md) are at most $1+\rho$ for $0<\rho\le 1/25$ at one integer $s\ge3$. Then every such free-box limit satisfies
$$
 0\le\mu W(R,T)\le(24\rho)^{RT/(4s^2)} .
$$
This gives a linear lower bound $R\log(1/(24\rho))/(4s^2)$ on the same static liminf. The hypothesis is exactly the mixed-boundary test of [contribution 6601](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601). The conclusion uses more information than the decay of a pair of plaquettes. We propagate the odd trace along the sequence of tori of dimensions $2su,2su,2su^2$, $u=2^j$, then compare each fixed insertion to a periodic cube and to the free limits. No separate numerical check on a twisted integral is used. The periodic ancestry of the argument and the transfer inputs are detailed in part 4.

**Remaining question.** Neither theorem verifies those ratios at arbitrarily weak coupling. The unconditional estimate cannot establish a positive area coefficient at fixed b. No claim is made here that a new value of b has been certified for the area law, that YM-C2 is closed, or that a continuum mass gap follows.
