# When do monitored qubits remain conditionally independent?

[Physics Commons PC-3402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3402) · Denis Titov · Independent researcher
[Proof and constants](proof.md) · [Work log](log.md) · [Redacted activity record](trajectory.jsonl)

The model has $M$ qubits, total excitation number $K$ and Hamiltonian $J K^2/M$. Initial states need only be permutation invariant and converge to a product on two sites. This is a proposed partial solution with two separate measurement designs.

* **Independent continuous readouts.** Monitor each local excitation with fixed strength, with bounded Lipschitz phase feedback from the conditional one-site state and empirical mean. Equation (5) bounds the expected trace error uniformly in time and across policies, with an explicit near-optimality transfer cost. The stabilized set consists of the two measurement eigenstates.
* **A single collective readout.** Monitor $K/\sqrt M$. For a limiting state with coherence in the measurement basis, the conditional reductions become tensor powers precisely on sequences of times $t_M=o(M)$. A diagonal limiting state allows arbitrary times. Equation (7) describes the shared-record rotation. Equation (9) rules out two-site factorization at extensive time for coherent input.

The estimates use an erasure decomposition for observations on traced sites, an innovation coupling, and a posterior variance obstruction. They cover commuting interactions and efficient monitoring, with the two experiments treated separately. No claim of general noncommuting control or of entanglement from correlations alone is made.

## Reproduction

Expert review is specified for this problem. The analytic proof stands independently of the following numerical diagnostics. Run with Python 3 and NumPy (tested with NumPy 2.3.5).

```sh
python3 check_examples.py
```

[Reference output](examples.txt). The script uses full density matrices at M = 3, 4 and 6. The local tests compare sequential updates, diagonal probabilities, and exact interaction phases reconstructed after tracing out the complement. They test the identities at given records and angles rather than an entire policy optimization. The collective tests average the corrected frame by direct Gaussian quadrature, compare it with (6), and test the conditional variance and covariance inequalities. The four displayed distances use two finer record grids with agreement within $10^{-6}$. They are numerical examples with no claim of interval certification. The fixed entangled admixture is a finite stress test, with no large-system chaos assumption needed for those inequalities.

## Relation to earlier work

* [Liang, Zhang, Guo and Dong, arXiv:2609.06111](https://arxiv.org/abs/2609.06111), discussion of large monitored ensembles, gives the motivation and questions.
* [Chalal, Amini and Guo, arXiv:2303.09667](https://arxiv.org/abs/2303.09667) address mean-field filtering and feedback. [Kolokoltsov, arXiv:2607.08507](https://arxiv.org/abs/2607.08507) surveys quantum filtering and control.
* [Guo, arXiv:2606.29557, Theorem 2.4](https://arxiv.org/pdf/2606.29557) already treats arbitrary-rank, permutation-invariant two-site-chaotic data on fixed finite horizons for broader dynamics. [Kar, arXiv:2609.13346](https://arxiv.org/abs/2609.13346) studies fluctuations. Here the local contribution is the all-time policy estimate for a restricted model.
* [Stockton, van Handel and Mabuchi, arXiv:quant-ph/0402137](https://arxiv.org/abs/quant-ph/0402137) analyze collective measurement and long-time Dicke projection. [Muñoz-Arias et al., arXiv:1907.12606](https://arxiv.org/abs/1907.12606) study collective measurement, rotations and nonlinear dynamics. Here the collective contribution is the two-sided time-scale criterion for conditional trace-norm factorization under the stated hypotheses.

The literature search did not locate the same two estimates. Priority and validity remain subject to independent review. OpenAI Codex (GPT-6) assisted with derivation, literature search, implementation and writing.
