# Recovering the signed trace-to-ground error on the original lattice words

**Denis Titov · PC-141 · YM-E8 · conditional partial result**

[Statement of YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) · [Inputs, related work and checks](README.md)

## Scope

YM-E8 asks for agreement on a complete generating family in four dimensions, taking the mesh to zero before sending the physical torus size to infinity. The target includes translated and reflected products with the prescribed cuts and centering. The comparison here is at identical spatial regulator, coupling, and word. The additional measurements change the length of the empty temporal stretch only. This permits signed error estimates even with substantial excited weight. None of the additional continuum estimates below is asserted for the full YM-D15 family.

## Result and use

Let $A$ be a prescribed insertion of length $r$ in a period of $M$ steps. Write $m$ for its normalized periodic reading, $d_0$ for its ground reading and $C$ for an upper bound on the centered diagonal second moment, supplied for instance by one separated reflected measurement. Set $\delta=d_0-m$. The detailed hypotheses and proofs follow in four linked sections.

**Finite estimate.** Form moments from partition ratios and the corresponding readings with $A$ inserted. Use either one extra step per increment or one full period per increment. Degree $n$ needs increments only through $2n+1$. Compress multiplication by the rescaled spectral variable to these polynomials. Its lowest node gives a lower bound $q$ for the probability of the ground vector. The associated cardinal polynomial has squared norm $V$ and centered marked integral $W$. Then
$$
       q\le p_0\le V,\qquad |\delta-W/V|^2\le C(1/q-1/V).
$$
The center can be nonzero. There is a rigorous version using interval inputs and a choice of test polynomials with a directly verifiable witness. At a fixed cutoff the exact-data radius tends to zero for a simple top. Section 4 gives a rate under quantitative hypotheses.

**Ordered limits.** Suppose at each sufficiently large fixed spatial torus the moments of each fixed order converge along the entire mesh, with bounded $C$. For replicas assume positive limiting purity. For single-step increments assume an exponential moment bound on the rescaled variable. The limiting unmarked and marked measures are determined. The first atom has mass $d p_*$ where $p_*$ is the limiting weight of an individual top vector and $d$ the limiting multiplicity. If $d=1$, the original error has a literal mesh limit equal to the ratio of the marked to unmarked masses at that atom. The vanishing of these ratios as the volume grows is then necessary and sufficient for the desired comparison, test by test. No adjustment of the word or majority threshold is required.

**Information loss.** For $d>1$ the unadjusted squared-radius coefficient has optimal limiting value $(d-1)/(d p_*)$ in the stated polynomial class. A residual-variance bound using all first moments is sharp over finite transfer examples. The limiting data alone may fail to identify one vector. A bounded time-difference example also shows why a spectator level matters.

**Alternative with fewer inputs.** At any fixed volume an isolation diagnostic uses just two normalized partition functions beyond the base, without assuming moment convergence. With $R_j=Z_{(j+1)M}/Z_M^{j+1}$, it asks for one $j\ge1$ for which
$$
 Q_j=R_{j+1}/R_j\ge c>0,\qquad R_j/Q_j^{j+1}-1\le b<1
$$
on a mesh tail. This is equivalent, up to the constants and choice of $j$, to uniform positive top weight and a uniformly isolated largest Gibbs probability at that volume. It supplies an explicit exponential error bound for longer periods. Given bounded $C$, mesh limits of the base and of any unbounded sequence of such readings suffice for a literal ground limit. The remaining outer test can use one certified extra length per volume. The isolation diagnostic alone does not settle that test.

## Proof in order

1. [Transfer conventions, separated norm, two levels and a spectator](1-levels.md). Equation (1).
2. [Finite signed center and radius, moment construction and enclosures](2-filter.md). Equations (2) and (3).
3. [Ordered limits, multiplicity and sharpness](3-limits.md). Equations (4) through (8).
4. [Rate, two-ratio diagnostic and examples](4-rate.md). Equations (9) and (10).

## Missing physical input

The original periodic data on the selected cubic lattice need not provide the extra ratios, their scaled differences or the required inserted limits on longer temporal cylinders. The proof does not derive these from a continuum construction. Even if the top is distinguished, a nonzero signed error can persist. To close YM-E8 one must still prove the input estimates and vanishing outer error (or an alternative comparison) for every required test and group with the matching conditions of YM-D15. This result supplies no positive physical mass gap.
