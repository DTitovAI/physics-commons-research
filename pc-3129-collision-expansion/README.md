# PC-3129 · Collision expansions and large-distance correlations in Kraichnan advection

Denis Titov · Independent researcher · AI-assisted with OpenAI Codex · 13 December 2026 UTC

**Partial written result for expert review.** The [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3129) concerns a nonperturbative operator product expansion and the algebra of scalar correlations at small and large separations. We study the translation-reduced homogeneous incompressible operator for $d\ge2$, $0<\xi<2$, at zero molecular diffusivity with smooth compactly supported isotropic forcing covariance. The forcing range is the unit of length except in Section 5.

## Results and reading order

1. [Angular operator and inverse](operator.md). A solenoidal interpolation on the finite configuration controls the radial covector uniformly, even through nested collisions. It gives a parameter estimate for the Mellin inverse and finitely many poles per finite real strip on the specified energy domain.
2. [Simultaneous collision expansion](fusion.md). For arbitrary finite particle number and a fixed partition with separated centers, the stationary correlations have expansions through any finite order in a common internal scale. The remainder is in a weighted energy norm. The prescription includes angular multiplicities, permutations, inhomogeneous terms and possible resonance logarithms. Higher-body roots are specified spectrally.
3. [Outer regime](outer.md). For nonzero forcing integral the leading term at separated shapes for every even $N$ has order $R^{-N(d-2+\xi)/2}$, with a Green trace recursion. The connected fourth correlation is of leading order on an open set.
4. [Zero forcing integral](matching.md). At four points the ordinary leading term disappears. Subtraction of the pair products and angular cancellation give an improved bound and an expansion prescription including contributions where all four points meet. In three dimensions at $\xi=4/3$ the bound is $O(R^{-8+\delta})$ for arbitrarily small $\delta>0$. Sharpness of this upper bound remains open.
5. [Explicit finite-distance test](diagnostic.md). In three dimensions at $\xi=1$ and nonzero forcing integral, no Wick reconstruction from the exact two-point function is uniformly exact on the specified neighborhood, for any $R$ greater than twice the forcing radius. A rigorous but small normalized lower bound on the supremum error is $1/4638564679680$.
6. [Successive fusions](algebra.md). Two nested coefficient extractions commute in the stated charts for harmonic data and for the forced four-point function. Product and logarithm rules are specified there.

**Limits.** There is no uniform passage here from positive diffusivity with arbitrary ultraviolet and infrared cutoffs. We do not classify all renormalized local products, solve arbitrary changes of fusion tree or give full outer expansions for all higher forced correlations. The assertions concern asymptotics with remainders in the stated norms. No claim of a convergent infinite series is required.

## Verification

Run `python3 -IB check.py` with the standard library. The [exact test](check.py) independently contracts the mixed Hessian using truncated rational polynomials, checks a rectangle and scaling, and verifies the two-pair polynomial reduction in 156 examples. [Output](check.txt). Run `lake env lean Fusion.lean` with the versions in the [local report](auxiliary-lean.json). The [ten auxiliary identities](Fusion.lean) cover algebra and a comparison inequality. Neither check verifies the functional analysis or the asymptotic theorem. The public catalogue specifies expert review. [Work log](log.md) · [technical selection](trace.jsonl).

## Prior work and attribution

* [Falkovich, Gawędzki and Vergassola](https://arxiv.org/abs/cond-mat/0105199), especially Section III.C.1 and the outlook, frame the question about both ranges and the mode algebra.
* [Bernard, Gawędzki and Kupiainen](https://arxiv.org/abs/cond-mat/9706035), especially Section 3, already set out a Mellin Green operator, reflected poles, angular zero modes and contour displacement for correlations. Those ideas and the zero-mode interpretation are prior work. Our analytic claims concern the estimates and domain in Section 1, the simultaneous partial collisions and the matching arguments.
* [Hakulinen, Theorem 1.1](https://arxiv.org/abs/math-ph/0210001) supplies the stationary pairing upper bound used in Section 3. We use the exact homogeneous operator and the compact forcing setting of that work.
* [Falkovich and Fouxon](https://arxiv.org/abs/nlin/0501006) discuss the zero-charge large-scale problem, anisotropic modes and two distant pairs. [Celani and Seminara](https://doi.org/10.1103/PhysRevLett.94.214503) also study large-scale passive scalar statistics. We distinguish the all-separations-large shape regime and explicitly retain the meeting of the two collision scales.
* [Pagani](https://arxiv.org/abs/1505.01293) uses a functional renormalization group approach to the operator product expansion. Our method uses the stationary elliptic hierarchy.

These comparisons are not a determination of scientific priority. The collision estimates, the expansion across all finer shapes in the energy norm and the powers surviving in Section 4 particularly merit independent review.

