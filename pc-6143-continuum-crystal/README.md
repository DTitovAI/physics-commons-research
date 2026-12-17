# PC-6143 · A continuum quantum crystal beyond Coulomb jellium

Denis Titov · Independent researcher

**Proposed full written answer to the existence question on the [public card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6143).** I choose one dimension and spinless bosons at density one. For every positive Planck constant the weakly selected thermodynamic state is pure and its common period group is exactly the integers. The unpinned limit is its uniform translate mixture. The pair potential has an ordinary hard core and a nonnegative oscillating tail bounded by a constant over distance. It is stable, decays and **is not tempered in the usual absolute-integrability sense**. This feature is central to the proof. The result addresses neither Gaussian bosons in eight dimensions nor crystallization for all stable interactions.

* [Continuum argument](proof.md) gives the model, shows that the mark of a particle modulo the period is confined to an arc by recurrence and finite energy, and proves selection, extremality and local trace-norm convergence for all reduced operators.
* [Chain argument](chain.md) proves a uniqueness statement at minimum mean energy. A comparison of constrained bridges determines the classical path law. Equality in a kinetic-energy inequality then fixes the off-diagonal entries. Neither part may be replaced by a calculation of the mean density alone.

## Comparison with the sources

[Blanc and Lewin, §3.3, equation (57) and the discussion following it](https://arxiv.org/abs/1504.01153) motivate persistence from a classical crystal and use translations of the full hierarchy of density operators. The example here is for one engineered interaction. [Jansen and Jung](https://arxiv.org/abs/1306.6906) treat one-dimensional quantum jellium with a compensating background. Here the background is absent and distant phase mismatches incur a divergent energy by recurrence. [Lewin, open problems 4 and 5](https://doi.org/10.5802/crphys.249) asks for charged systems. Those questions remain untouched.

For context on Euclidean oscillator specifications see [Kozitsky and Pasurek](https://arxiv.org/abs/math-ph/0609045). The auxiliary result here is for infinite time, bounded intervals with Dirichlet walls and minimum-energy states. An earlier [local perturbation argument in PC-3543](https://github.com/DTitovAI/physics-commons-research/blob/f70bb39d4942aa4c3fee9a7f35ad0b91a3e72e61/pc-3543-metastate-response/pressure.md) suggested the two signs of the energy test in Section C of the chain proof. The spin-glass theorem is not used as an input. The earlier [free-volume comparison in Problem 57](https://github.com/DTitovAI/physics-commons-research/blob/3cbb60e8206ccd97bb923059f8d5230d64f89416/problem-57-disk-pressure/pressure.md) motivates separating a trial with slots from the need to deduce those slots independently in the full ensemble.

## Local verification

Run from this folder with Python 3.9 or newer and a Lean 4.35.0 Mathlib installation for the third command.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Arc.lean
```

[Checks](checks.txt), [Lean report](lean-report.txt), [work record](log.md), [selected technical entries](trace.jsonl). The tests are diagnostics and Lean covers auxiliary scalar steps. I used the public statement. The official package probe returned HTTP 401. I request independent mathematical review of the two written proofs and of the scope of the existence statement.
