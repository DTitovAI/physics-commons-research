# Entanglement depth and a D=256 state on the open triangular antiferromagnet

Partial result for [OpenPhysics-Bench 21](https://openrsi.foundation/openrsi-physics/#task-triangular-heisenberg-mps). On the exact 385-bond cluster any six-producible mixed state has energy at least **−280.08** in Pauli units. This applies to arbitrary partitions and complex amplitudes. Our own real MPS has maximum bond dimension 256, no gates, and certified mathematical energy in **[−294.907554, −294.905734]**. It therefore needs depth at least seven, including after mixing in 5% white noise.

Two runs of the task checker gave **L2, 20.0347 points**, energy −294.9066438158174, using built-in records. This is also below the task's DMRG comparison at bond dimension 1024. The comparison is specific to those entries. No claim of best known energy, of a minimum at fixed bond dimension or of optimal entanglement-depth thresholds.

[Proof](proof.md) · [Official output](check_output.txt) · [Technical record](trace.jsonl) · [Search and diagnostic log](log.md) · [Checksums](SHA256SUMS)

## Verification

Use Python 3.12 and NumPy, with assertions enabled. The following are separate tests.

```sh
python3 groups.py
python3 cross.py
python3 contract.py
```

- [Group certificates](groups.txt). Numerical proposals are regenerated and then tested with integer matrices. The projection step count may vary. All listed groups must pass.
- [Regression tests](cross.txt). Direct complex examples check the two-copy identity. Product stripes and 72 singlets test the sign of the two-site contractions.
- [Energy enclosure](energy.txt). The default contraction is integer. The optional `python3 contract.py --split` implements an additional check under the ordinary binary64 dot-product assumption.
- Authorized users of the [official benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/triangular-heisenberg-mps) can run the original checker against [the submission](submission/mps.npz). It evaluates the variational state and does not certify the separate mathematical result.

## Context

[Gühne and Tóth, Section V](https://arxiv.org/pdf/quant-ph/0510186) give a triangular-lattice energy witness for two-producibility. The mathematical result proposed here concerns arbitrary blocks through six and the finite open geometry. For the numerical context see [Variational Benchmarks for Quantum Many-Body Problems](https://arxiv.org/abs/2302.04919) and [Moss et al.](https://arxiv.org/abs/2505.20406). The thresholds used for grading are the task's own. Its source cutoff is 2026-11-10. No third-party lattice states or benchmark run scripts were used.
