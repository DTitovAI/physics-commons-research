# PC-5448 · How much of a large box belongs to the unbounded component?

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5448) · [Proof, Sections 1–3](proof.md) · [Sections 4–7](blocks.md)

**Claim for review.** At every fixed supercritical level, including zero, and in every dimension $d\ge3$, the probability of a fixed positive deficit below the infinite component's mean volume fraction is bounded above and below by exponentials of negative constants times $R^{d-1}$. The constants may depend on the level, deficit and dimension. This is a proposed full written answer to the card.

### What changes from a hitting probability to a density bound

A box may be visited by a very thin arm. We first collect a positive fraction of its volume at a slightly lower excursion parameter. A maximum coupling of the constant white-noise coordinates supplies additional local connections at the target parameter. A two-layer grid keeps track of two different arms even where they use the same tile. After these connections, the deficit is controlled by the volume enclosed by rare clusters of unsuccessful blocks. The argument uses one fixed block scale for all large observation radii.

### Relation to the literature

* [Muirhead and Wigman, Section 1.3.1](https://arxiv.org/abs/2406.09659) discuss the analogue of (1.15) in Euclidean fields. Their spherical results have a different geometry.
* [Severo, equation (1.6)](https://ahl.centre-mersenne.org/item/10.5802/ahl.141.pdf) controls the chance that the box misses the unbounded component. We also use [uniqueness](https://arxiv.org/abs/2208.04340) and the [strictly supercritical nature of the zero level](https://arxiv.org/abs/2108.08008).
* Compare [Dembin and Severo, Section 4 and Lemma 4.2](https://arxiv.org/abs/2311.00555) for the reduction in the number of surviving classes in Voronoi percolation. In this work the fresh marks act on independent projections of the underlying noise. We prove the contact and cost estimates for this Gaussian model.
* [Cheng, Liu, Shao and Xu, Assumption 2.2 and Theorem 2.3](https://arxiv.org/abs/2610.37240) give quantitative central limit results. A polynomial uniform error on the distribution function would not establish an exponentially small fixed deficit. We do not use their assumption (M5).

### Verification and limits

The proof is analytic. The following checks are supplemental. In this directory run the first line using Python 3.12 with assertions enabled. Use the second in a Lean 4.35.0 Mathlib environment with the indicated file available.

    python3 -B check.py
    python3 -B stress.py
    lake env lean Layers.lean

[check.py](check.py) tests the normal marginal, a deliberately wrong thinning, small two-colour arrays and hole covers. [Layers.lean](Layers.lean) checks scalar CDF algebra, contraction of the arm count and the final volume margin. It assumes the merger inequality when deriving the terminal count. The continuum argument is written. Neither a formalization of the registered theorem nor an official checker verdict is supplied.

[Additional checks](stress.py) · [Python output for check.py](checks.txt) · [Lean output](lean-report.txt) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [Digests](SHA256SUMS)

OpenAI Codex assisted with the research, derivation, development of tests and drafting.
