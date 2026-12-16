# Literature, derivation and checks

## Relation to the question

- [Morse, Kim, Steinhardt and Torquato](https://arxiv.org/abs/2304.09139) discuss the accuracy needed for stealthy configurations and the question of low-frequency transparency. [Kim and Torquato](https://arxiv.org/abs/2401.08448) give strong-contrast results. Their explicit third-order transparency analysis for transversely isotropic media uses TM. Equations (43)–(44) distinguish the second-order cases. I make no claim of a contradiction at those orders. A second-order **amplitude** distinguishing two geometries does not establish a second-order power loss.
- [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1508.04728) describe stacked-slider phases. I use a binary random shift and randomize the frame, optionally also the aspect at fixed density. The residual order of individual realizations is important in comparing this geometry with the ensembles used for [PC-1333](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1333).
- [Klatt, Steinhardt and Torquato](https://arxiv.org/abs/2507.22377) study layered media. [Vanoni et al.](https://arxiv.org/abs/2509.13502) analyze a one-dimensional Anderson model with stealthy disorder. [Barsukova et al.](https://arxiv.org/abs/2507.05253) study wave dynamics in two-dimensional photonic crystals. Here an infinite set of closed transverse diffraction orders couples to one propagating order in a continuum disk geometry.
- The step from an obstruction on two special sequences to a positive typical exponent uses the invariant holonomy results of [Backes, Brown and Butler, Proposition 4.1 and Theorem 4.2](https://arxiv.org/abs/1507.08978). Their hypotheses are verified on the occupied two-symbol shift. Vacuum symbols are used for the boundary comparison. No independence of successive matrices is assumed.

The proposed contribution is the analytic obstruction for exact TE slab scattering, together with exponential estimates at fixed parameters before the infinite-length limit. The literature comparison is limited to the sources and search scope recorded here. Independent review of priority and scope is requested.

## Development

1. The method of separating repeated interactions from terms involving distinct objects was suggested by the calculation in [PC-6707, issue 1811](https://github.com/OpenRSI-Foundation/physics-commons/issues/1811). For disks the offset cancels within a row, while propagation to another row through an odd closed harmonic keeps the sign. Choosing shifts of zero or half a period keeps the exact transfer real. The coefficient can be computed by the mean value property on a disk.
2. The first extension removes exceptional angles from the argument. Ellipticity alone allows a common invariant probability. Its combination with the loop commutator excludes bounded groups, while a rank-one limit and the nonzero trace exclude invariant finite sets in the unbounded case. This covers rational rotation angles as well. The expansion uses fixed negative inverse-permittivity contrast first, then small positive wavenumber.
3. The second extension treats the mean. A positive typical rate alone does not give an exponential estimate on mean power. A change of coordinates using past holonomies makes the next step depend on the past and a fresh bit. Compactness of stationary laws gives a block estimate on negative moments. This also controls angular averaging up to a measure-zero set of parallel incidences.

## Independent evaluation of the leading coefficient

For a row separation $b>0$ set
$$
 K_b(x)=\sum_{\ell\in\mathbb Z}\frac{b^2-(x+\ell a)^2}{2\pi(b^2+(x+\ell a)^2)^2}.
$$
This is a derivative of the periodized free logarithmic kernel. Its Fourier coefficients are $|\kappa|e^{-|\kappa| b}/(2a)$ at $\kappa=2\pi m/a$, obtained by differentiating the Poisson kernel in $b$ with a factor $-1/2$. Thus (11) in [defect.md](defect.md) is also
$$
 c=\frac{4(\pi r^2)^2}{a}\sum_{j\ge1}\big(K_{jh}(0)-K_{jh}(a/2)\big).
$$
The finite image evaluation in [check.py](check.py) uses a symmetric half-period displacement, 11 vertical neighbors on one side with the factor for both sides, and horizontal indices from $-2400$ to $2400$. It agrees with the odd-mode series within relative error $10^{-7}$ in four geometries. For $a=h=1$ and $r=1/8$ the two estimates give approximately $0.000226606967$. The sign in the proof follows from the exact series. The numerical comparison is a diagnostic, without a certified truncation bound.

The separate script checks 384 exact flux identities, 128 endpoint comparisons, commuting and noncommuting controls and three pair-sign variances. These products are synthetic tests. Lean covers scalar transfer identities only.

OpenAI Codex was used for mathematical development, source comparison, checks and drafting. [The technical selection](trace.jsonl) records UTC research notes, selected sources and searches, successive file writes and verification results. Test times are recording times at completion. Personal executable paths are removed where marked. The files in [SHA256SUMS](SHA256SUMS) define the submitted version.
