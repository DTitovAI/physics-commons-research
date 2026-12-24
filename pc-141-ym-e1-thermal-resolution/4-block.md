# 4. Application to the selected family

Use exactly the defining isotropic SU(2) Wilson action of [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/), with the coupling expressed as the coefficient $b>0$ of $1-\tfrac12\operatorname{Tr}U$ in the plaquette action. Use the same $b$, spatial torus, time step $a$ and probability Haar convention at both time lengths. Spatial sides are at least two, as they eventually are for each fixed physical torus. The physical scale, action and selection of regulator pairs belong to [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). No matching of distinct actions or bare parameters is inferred.

## A prescribed physical resolution

For a spatial volume of $V$ sites put
$$
 B=64 V+\tfrac32\log(1+b)+\log\log(e+b),\quad
 M_0=13000+4\log^+(1/b),\quad C=B+M_0+1 .
$$
Given $\epsilon>0$ in inverse physical length units, choose the smallest even integer $n\ge2$ with $n a\epsilon\ge C$. Read the two periodic partition functions at $n,2n$. Then
$$
 0\le\frac m a-\frac{G(P_n)}{na}\le\epsilon,\qquad
 \left|\frac m a-\frac{-\log E_n}{na}\right|\le\epsilon . \tag{9}
$$
Indeed [section 2](2-trace.md) gives $\log\operatorname{Tr}T\le B$, [section 3](3-local.md) gives $m\le M_0$, and $\log(1+\sqrt2)<1$. Apply (2) and (3) of [section 1](1-readout.md). This argument uses the full excited complement. It requires no overlap of a particular observable with the first excitation, no a priori isolation estimate and no bound on the excited trace in physical units.

Let $a=a_N$ and take the selected spatial regulators $p_k$ and their actual coefficients for each $(N,k)$. For fixed $\epsilon_*>0$ choose $\epsilon=\epsilon_*/k$ independently of $N$. Equation (9) implies the following equality, also for extended limits.
$$
 \liminf_{k\to\infty}\liminf_{N\to\infty}\frac{m_{\rm lat}(N,p_k)}{a_N}
 =
 \liminf_{k\to\infty}\liminf_{N\to\infty}\frac{G(P_n)}{n a_N}
 =
 \liminf_{k\to\infty}\liminf_{N\to\infty}\frac{-\log E_n}{n a_N}. \tag{10}
$$
The time length on the right depends on both indices. At fixed $k$ the inner lower limits differ by at most $\epsilon_*/k$ when finite, and are infinite together otherwise. No limits are interchanged.

There is a single-tolerance formulation as well. YM-E1 holds **if and only if** for some fixed $\epsilon>0$, on each sufficiently large physical torus and every sufficiently fine selected mesh on that torus, the schedule at that $\epsilon$ gives
$$
                  E_n\le e^{-2\epsilon n a_N}.
$$
Indeed this estimate implies a physical gap of at least $\epsilon$. Conversely, a uniform physical gap of $3\epsilon$ implies the estimate by (9). If the tested estimate holds only up to a factor $e^d$, subtract $d/(na_N)$ from the certified lower bound. No proof of this exponential estimate on the physical family is given here.

## Cost and relation to existing tests

The schedule grows with the spatial *site count*. It can require enormous time lengths and exponentially small deficits. Two partition functions are enough algebraically. We do not bound the work of computing them to the needed precision. The nonnegative representation (3) separately permits estimating the integrated deficit.

* [Yu, issue 4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770) gives the lower estimate from a high purity and propagates it from one box to larger spatial regulators with a loss. [Ursachi, Theorem 1](https://zenodo.org/records/25410008/files/A_Mass_Gap_Test_on_One_Wilson_Cube_2026-12-19.pdf) uses a different ratio with two fitted physical lengths. Here the data are required **on each target spatial torus**. We do not improve their spatial propagation constants or deduce (9) from observations on just one smaller torus.
* The abstract family in section 1 with $K=\lceil e^{cV}\rceil$, $z=e^{-\delta a}$ and $c,\delta>0$ has a physical gap $\delta$. When $na=o(V)$, $Kz^{2n}\to\infty$, and $P_n\sim1/K$. Thus a general spectral argument with only a log trace budget of order $V$ cannot ensure a positive $G(P_n)$ at such shorter lengths. This does not prove a matching volume lower bound on Wilson lattices.
* There is also an obstruction **on Wilson lattices**. For any four-rectangle of $v$ sites, (6) and (7) bound its partition function above and below by
$$
 (1+b)^{-(9v-3)/2}\log(e+b)
$$
times $e^{64v}$ and $e^{-150v}$ respectively. Use the multipliers at the end of section 2 without the division by (5). Applying this to the doubled cylinder above and two single cylinders below gives
$$
 P_n\le e^{428 n V}(1+b)^{-3/2}/\log(e+b).
$$
In particular when $b\to\infty$ and $nV=o(\log b)$ even varying the periods this way leaves the lower readout zero eventually. We do not assert this is the growth regime of YM-D15. [Section 5](5-asymptotic.md) obtains the exact coefficient at fixed lengths.
