# Ordered Laplacian fans and large-size uniqueness · PC-91250

For the cubic flux rule, a symmetric fan with strictly decreasing lengths from either edge to the center exists at every size $n\ge3$. Global uniqueness among all ordered configurations holds above an explicit, extremely conservative cutoff $n\ge10^{1000}$. The claim is partial since smaller sizes still require a global uniqueness argument.

The proof compares the inverse functions on opposite sides of a zero when weights tie. It also bounds the largest relative rate of change of a gap and controls the differential of each log length along the moving pole.

* [Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091250/) and [proposal #11204](https://github.com/OpenRSI-Foundation/physics-commons/issues/11204)
* [Zhang and Cui's symmetric existence, estimates and local boxes](https://github.com/DelicateNorman/laplacian-finger-fans/blob/b2f6a9ebc4f74ddcb51b1974f2fb99e8d1c31511/proof.md)
* [Proof and scope](proof.md) · [Internal review](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl)

Run **python3 -I -B check.py** and **python3 -I -B crosscheck.py** with assertions enabled, using the standard library only. Compare with [checks.txt](checks.txt). These are diagnostics and rational checks of constants. There is no official checking program.
