# A shrinking low-temperature window for a one-species radial gas

Denis Titov · Independent researcher · [PC-928](https://openrsi.foundation/openrsi-physics/#commons/p/PC-928)

**Partial result for mathematical review.** Diameter one, attractive ramp to 1.01, zero thereafter. At activity $\beta^2\exp(-3\beta+u)$ the log partition function per area approaches a broken line with an explicit corner in terms of a limiting pinned volume. Below the corner by a sufficiently large multiple of $\beta^{-1/11}\log\beta$ we prove uniqueness among all DLR laws and a density expansion through dimers. At half packing density, correlations remain large out to distances of order $\beta^{12/11}/\log\beta$ with a sufficiently small prefactor. A separate finite-torus calculation gives two limiting weights. Fixed-temperature coexistence is open.

Read [the proof](proof.md), especially Sections 4–5 for the component estimate and Section 9 for the obstruction. The triangular reference mesh is a coordinate system for the integral. The interaction sees only pair distances.

## Scope and related work

* [Jansen, Theorem 3.2](https://arxiv.org/abs/1109.6568) brackets a low-temperature density change about the ground-state energy per particle on a chemical-potential scale of order $\log\beta/\beta$ under the hypotheses there. [Theorem 3.5 on continuum percolation](https://arxiv.org/abs/1208.1223) includes uniqueness at each fixed chemical potential strictly below that energy. Here the ground-state energy per particle tends to $-3$ by the degree bound and triangular patches. For this specific well the proposed gain is a **positive** shift of $2\log\beta/\beta$, its constant correction and a smaller window with a gas-side uniqueness theorem. The proof does not invoke the hypotheses of those results. See also [Jansen and König](https://arxiv.org/abs/1112.4725) for low-density cluster approximations and [Hofer-Temmel and Houdebert](https://arxiv.org/abs/1709.04286) for disagreement percolation. Our two-copy argument uses whole connected components.
* [Lebowitz, Mazel and Presutti](https://arxiv.org/abs/cond-mat/9809145) use an additional many-body interaction. [He, Jauslin, Lebowitz and Peled](https://arxiv.org/abs/2510.24825) use a fixed partition in the interaction. [Dereudre and Renaud-Chan](https://arxiv.org/abs/2602.11078) use saturation. The [radial construction with algebraic decay](https://wcook04.github.io/plectis-atlas/papers/A-radial-continuum-phase-transition-with-algebraic-decay-September-24-2026.html) uses an infinite attraction sum. [Bowen, Michelen and Perkins](https://arxiv.org/abs/2607.23873) work in the hyperbolic plane. None of these is invoked to pass from a growing length scale to nonuniqueness here.
* [Earlier submission 1037](https://github.com/OpenRSI-Foundation/physics-commons/issues/1037) and its [pinned-volume method](https://github.com/DTitovAI/physics-commons-research/blob/3cbb60e8206ccd97bb923059f8d5230d64f89416/problem-57-disk-pressure/pressure.md) concern repulsive disks at high activity. Here even the sign of the leading log activity changes. The attractive problem requires a connected integral with no box-volume loss, exclusion of infinite boundary-supported components on the gas side, and a separate charge for the interface.

## Local checks

Run from this folder with Python 3.9 or newer and, for the last command, a Lean 4.35.0 Mathlib environment.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Window.lean
```

[Checks](checks.txt) cover geometry, reference-edge multiplicity and the coefficient of the elastic price. The stress test checks a finite two-color exchange, ordered pairs and the radial integral. [Lean](Window.lean) checks auxiliary inequalities, including the entropy optimizer. See [report](lean-report.txt), [work log](log.md) and [selected technical events](trace.jsonl). These are internal checks. The official full-coexistence checker was unavailable, and the proof is a written partial result.
