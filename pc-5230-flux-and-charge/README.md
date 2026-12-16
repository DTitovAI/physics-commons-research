# What charge-flux winding can force at finite density

Denis Titov · Independent researcher · [PC-5230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5230)

**Partial result for mathematical review.** The question permits sufficient hypotheses. We provide such a theorem, together with an obstruction to free examples and a comparison showing what can happen with degeneracies. We leave the bare simple-spectrum problem open.

* [Transport theorem](proof.md). In a uniform imaginary gauge model the two additional tests are decay of dipole memory on the fluctuation scale and regularity of the charge generating functions in the Hermitian parent. Nonzero winding with a uniform spectral gap then gives a size-independent positive fraction and displacement. The proof even allows a decreasing bias. We do not demonstrate a specific simple interacting family meeting every assumption together.
* [Free obstruction](free.md). For a single orbital per site, bounded finite-range hopping and $\min(N,L-N)>R$, where $R$ is the range, winding requires point-gap distance $O(1/L)$. This holds for every arithmetic relation between $N$ and $L$.
* [Interacting example](defects.md). A translation-invariant chain has distance at least $3/2$ and winding of magnitude one or two for all sufficiently large lengths. In a basis respecting the conserved labels, a fraction tending to one has vanishing displacement. The open spectrum has exact degeneracies. This is explicitly **outside** the simple-spectrum counterexample target.

## Relation to previous work

[Many-body topology of non-Hermitian systems](https://arxiv.org/abs/2202.02548) gives the flux formulation and investigates the connection to the open chain. [The interacting Hatano–Nelson model](https://arxiv.org/abs/2201.12653) and [full counting statistics](https://arxiv.org/abs/2208.12017) motivate separating winding, state selection and charge profiles. [Non-Hermitian Mott skin effect](https://arxiv.org/abs/2309.14111) concerns a different transport observable. [The unidirectional Bose–Hubbard work](https://arxiv.org/abs/2610.04331) compares selected states. [Fragmented fermion spaces](https://arxiv.org/abs/2411.03649) and [random imaginary gauges](https://arxiv.org/abs/2611.19205) are related settings. We use a deterministic one-site translation-invariant interaction. The comparison above concerns a specified full basis and an explicit uniform gap.

Two methodological links are the ordered labels of [PC-3079](https://github.com/OpenRSI-Foundation/physics-commons/issues/476) and the displacement phases of [PC-5362](https://github.com/OpenRSI-Foundation/physics-commons/issues/1595). Here equal bonds of spinless occupations supply the labels, and the twist estimate is a finite ring bound. Neither earlier theorem is a premise.

## Reproduction

Run `python3 -B check.py` with Python 3.10 or later. The [script](check.py) checks trace identities in rational arithmetic, enumerates the small ring and cut-chain transitions, and tests the rounding algorithm numerically. See [output](checks.txt). Run `lake env lean Bounds.lean` in a Lean 4.35.0 project with Mathlib, using the appropriate path to [Bounds.lean](Bounds.lean). The [compiler record](lean-report.txt) concerns scalar estimates and list identities only. The formalized statements do not cover the spectral or asymptotic theorems. We have no official Lean checker verdict.

[Work log](log.md) · [selected technical record](trace.jsonl) · [hashes](SHA256SUMS)
