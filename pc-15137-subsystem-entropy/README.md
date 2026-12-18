# PC-15137 · A subsystem maximum-entropy construction at strong coupling

**Proposed full solution** in the finite-volume setting of [the card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15137), motivated by [Trushechkin et al., question (h)](https://arxiv.org/abs/2110.01671).

Given a trial density matrix, the bare bath, the interacting Hamiltonian and inverse temperature, use the entropy and physical energy per copy of a controlled preparation, subtracting the corresponding free bath quantities. The controls penalize discrepancy of average subsystem observables from the trial. Explicit finite traces converge uniformly for a fixed finite bath, including pure trials. An alternative uses a one-copy differential equation with a compensated local field. Neither prescription needs the equilibrium marginal, an effective Hamiltonian of mean force or a second optimization over joint states.

The reduced Gibbs state uniquely maximizes the trial entropy at the specified thermodynamic energy. The entropy loss is at least half the squared trace norm distance in nats. This uses a specific excess convention for the subsystem, allowing nonlinear energy and possibly negative entropy. A supplementary spectral cutoff result for a fixed bath with bounded interactions has narrower hypotheses. No general infinite-volume limit is claimed.

## How to check

Read [the proof](proof.md) and [the source comparison and internal review](review.md) first. The Commons card calls for expert assessment. There is no official checking program for this card. The supplied tests are independent of any project checker.

From this directory, using Python 3 with NumPy (tested with Python 3.12.14 and NumPy 2.3.5), run

```sh
python3 -B check.py
```

Compare to [checks.txt](checks.txt), allowing for last-digit differences. Run with assertions enabled. The script tests finite examples. For the auxiliary [Lean lemmas](Bounds.lean), use Lean 4.35.0 with Mathlib in a configured project, running `lake env lean Bounds.lean` from a directory containing that file. See [the Lean report](lean-report.txt). Neither the numerical study nor the auxiliary lemmas constitute a formal verification of the main result.

[Development log](log.md) · [Selected technical events, UTC](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher. Research, drafting and testing assisted by OpenAI Codex. Submitted for independent mathematical review.
