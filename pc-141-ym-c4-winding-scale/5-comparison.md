# 5. Comparison and attribution

The problem is [YM-C4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C4/) in the [PC-141 collection](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/). We address the cost of one precise sufficient criterion, at unit spacing and fixed Wilson coupling, and derive additional Wilson loop bounds. The target concerns a local gauge-invariant plaquette in every free-box limit.

## Direct predecessor

[Contribution 6601](https://github.com/OpenRSI-Foundation/physics-commons/issues/6601) by Denis Titov is the starting point. Its fixed [test](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md) and [free-limit argument](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/2-limits.md) motivate the scale question. The new obstruction only needs the definition of the ratio, regardless of the sufficiency argument.

| Quantity | 6601 | This argument |
| --- | --- | --- |
| Rectangle deficit at side scale $u$ in applicable mixed geometry | $O(u^{3/2}/b)$, (14) | $O(u\log(2+u)/b)$, (1), with shorter side inside the logarithm |
| Winding spectral ratio | at least $1-C/\sqrt b$ for $L\le c\sqrt b$, (15) | at least $1-C/b$ for even $6\le L\le cb/\log(2+b)$ |
| Mean winding square on those respective ranges | at least $c/\sqrt b$, (20) | at least $1-C L\log(2+L)/b$ |
| Necessary test length | at least $c\sqrt b$ | greater than $cb/\log(2+b)$, with a bound on the actual finite-time cut contribution |

These are asymptotic scale comparisons. Constants can differ. No finite numerical crossover is asserted.

The [previous path argument](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/3-paths.md) supplies the raw transfer expansion and the common Gaussian perturbation. We restate these steps. This time the approximation estimate uses a reciprocal averaged lag weight. A mixture of two ways of choosing the anchor gives coefficient one in the recursion, and transverse jumps are distributed over different edges at both ends. The new winding proof uses a single-vertex character projection and a weighted cyclic Hölder estimate in place of the [earlier response bound](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/4-winding.md).

## Other relations

- The four-dimensional use of dispersed paths in [6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476) has two transverse directions available to a rectangle. In three dimensions only one remains, and we alternate which direction is used for transfer. The idea of dispersing paths is prior work.
- The finite transfer and thermal purity setting includes [4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770) and [6454](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454). We need the particular direction selected by a free face. The new identity resolves its projection error into revealed pieces. The estimates concern the Wilson system with two periodic axes and a third axis that may have free endpoints.
- [4731](https://github.com/OpenRSI-Foundation/physics-commons/issues/4731) by Huai-Ming Yu and [6645](https://github.com/OpenRSI-Foundation/physics-commons/issues/6645) by Denis Titov give lower bounds on logarithmic cost for 3D SU(2). Here (13) bounds that cost from above on periodic limits. The two-sided consequence in part 4 uses the earlier Gibbs-state result with its own coupling normalization. The sufficient area-law test in [6645, part 4](https://github.com/DTitovAI/physics-commons-research/blob/9ad9f07281f3c142f88809443a0f171b10a0652c/pc-141-ym-c2-transverse-fillings/4-flux.md) uses the same three ratios as 6601 and is therefore subject to the same necessary scale.

The catalogue and issue-body comparison is limited to the available records. No general claim of priority, expert validation or benchmark eligibility is made.
