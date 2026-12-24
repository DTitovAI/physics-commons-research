# Positive-time SU(2) Wilson loops in four dimensions

**Partial result on [PC-141, YM-D11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D11/).** The first result is for the Wilson probability measure itself. The second and third address how little spatial information suffices to select a limit, under an earlier energy tightness hypothesis. The counterexamples are comparison laws with the same evolution.

Use the unit periodic four-torus, mesh $a=1/N$, by measuring distance in units of the selected physical side and time in units of its square. Identify $SU(2)$ with unit quaternions. Write $\mathrm{sc}$ for half the defining trace and use the Euclidean quaternion norm. Count each unoriented elementary plaquette once. Set
$$
 E=\sum_p (1-\mathrm{sc}H_p)=\tfrac12\sum_p|H_p-1|^2.
$$
The initial Wilson law has density proportional to $e^{-\beta E}$ relative to product probability Haar on positive links. The defining flow in lattice time $s$ is $\dot U_e=-G_e U_e$ where $G_e$ is the left gradient of $E$ in the unit quaternion metric. Physical time is $t=a^2s$. Put $W(c,t)=\mathrm{sc}\, U(c,t)$ for the normalized trace of a path product, ordered from its starting point. All comparisons at positive time refer to the actual nonlinear finite-lattice flow.

## Theorem A. Dissipation on the Wilson family

Uniformly for large $\beta$, $N\ge 4\beta$ and either parity, at every lattice time $s\ge\beta^{2/7}$,
$$
 N^{-4}\mathbb E_\beta E(s)\le C\beta^{-10/7}. \tag{A}
$$
In particular the bound holds at every fixed positive physical time along the logarithmic family in [D6](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D6/). It improves the propagated bound $9/\beta$ of [Huai-Ming Yu #4736, (27)](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md). The constants here are absolute, with no optimized numerical threshold.

Consequently the unconditional comparison and time tightness in that work, §7.4, extend from $B=\beta^{1/4}$ to $B=\beta^{5/14}$ lattice steps, with windows of order $B^2$. At any deterministic observation time $s_N\ge2B^2$, all bounded-length approximations of a fixed curve in these rescaled units agree in probability in the limit, uniformly over bounded forward rescaled times. The associated trace paths are tight. For deterministic contractible loops of $o(B)$ steps the trace converges in mean to 1. See [III](3-dissipation.md) for the bounds and quantifiers. At fixed physical size $aB\to0$ is a limitation.

## Theorem B. Local data that select a macroscopic limit

Fix a physical time $\tau>0$. Consider any sequence of translation-invariant initial laws with
$$
 \{E(t_*/a^2)\}_{N}\ \text{tight for one fixed }0\le t_*<\tau . \tag{T}
$$
Here the argument of $E$ is lattice time. No moments of this energy or of the limiting local derivatives are assumed. The following conditions are equivalent.

1. At time $\tau$ the joint laws of the **one-site curvature derivatives**, modulo simultaneous color conjugation, converge through all finite orders. Concretely use $Q_{ij}=(H_{ij}-1)/a^2$ for all ordered signed coordinate planes at the origin and all iterated forward covariant differences $D_I Q_{ij}$ there, in physical units as defined in [I](1-calculus.md). Take only finitely many orders at a time.
2. A countable family of bounded traces in a single shrinking box has convergent expectations. The paths are given in [VI](6-tests.md). Take any prescribed integer $R_N\to\infty$ with $R_N/N\to0$. The tests use repeated and translated elementary words and finite concatenations. Arbitrarily many traversals are allowed.
3. Expected normalized traces converge for all fixed closed coordinate polygons contained in an arbitrarily small fixed neighborhood of the origin, with rational vertices and consistent rounding. It suffices that this hold in one such neighborhood. There is no common polygon length bound in this condition.
4. For every finite family of fixed rectifiable contractible loops on the torus, all the corresponding traces at time $\tau$ converge jointly in law, independently of closed lattice approximations converging uniformly in parametrization with uniformly bounded physical lengths.

In particular 1 or 2 supplies the missing selection of a reference circle under (T). The equivalence concerns the whole class of loops. Condition 1 is not asserted necessary for just one circle. The noncommuting color directions, including their relative orientation, are retained. Ordinary polynomial moments without a determinacy condition cannot replace convergence of the joint laws.

## Theorem C. Sharp length cost for a shrinking observation box

Let $R_N\ge1$ be integer radii in lattice units, $r_N=R_N/N\to0$, and $d_N$ nonnegative integer length budgets. For two sequences satisfying (T), compare expected traces at $\tau$ on all closed nearest-neighbor words in the lifted box of radius $R_N$ about the origin with at most $d_N$ steps. Suppose the supremum of the absolute differences tends to zero, counting a trivial word.

This forces asymptotic agreement for every fixed contractible circle, with arbitrary admissible approximations in the two sequences, **for all such pairs of laws if and only if**
$$
 R_N\to\infty,\qquad
 \frac{d_N R_N}{N^2}\, r_N^k \longrightarrow\infty
 \quad\text{for each fixed integer }k\ge0. \tag{C}
$$
In the sufficient direction all joint subsequential trace laws agree on common subsequences. In the necessary direction there are counterexamples even with a uniform exponential moment of the entire initial action $E$ at some positive exponent. The two laws may be chosen gauge invariant. They are not the Wilson Gibbs law. This is a criterion for comparing sequences, with a separate convergence criterion in Theorem B.

For example, with $R_N=\lfloor N/\log N\rfloor$ one may use $d_N=\lceil N\exp(\sqrt{\log N})\rceil$, whereas $N$ times any fixed power of $\log N$ fails as a universal budget at this radius. In a box of radius $\lfloor N^\gamma\rfloor$, $0<\gamma<1$, no fixed polynomial budget is universal.

## Proof and scope

* [I. Flow identities and difference calculus](1-calculus.md)
* [II. Short-time estimates for the Wilson initial law](2-initial.md)
* [III. Heat averaging and proof of A](3-dissipation.md)
* [IV. Local bounds of every order and terminal analyticity](4-regularity.md)
* [V. Determination from a single site](5-recovery.md)
* [VI. Bounded tests, equivalence and sufficiency](6-tests.md)
* [VII. Obstructions at every deficient budget](7-obstruction.md)
* [Audit and prior work](audit.md)

Theorem A by itself does not prove (T) at fixed physical scale. Neither (T) nor convergence of the positive-time one-site laws has been deduced here from D6. The statement of D6 controls a calibrated hierarchy of local insertions away from coincidences. The tests above involve nonlinear evolution and resolutions that depend on the mesh. The fixed physical Wilson circle on the selected family and the mass gap remain open here.
