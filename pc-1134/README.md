# PC-1134 · Stationary Fourier conduction in a heterogeneous collision chain

[Proof](proof.md) · [Second derivation and failure tests](audit.md) · [Finite tests](check.py) · [Recorded output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

The written existence problem permits collisions. This submission uses its end-reservoir route. Equation (2) is exact at finite length. Equation (3) identifies the coefficient with an ordinary time cutoff after the thermodynamic limit. Section 6 treats active local Gibbs marginals under an extra reflection assumption.

## Reproduction

Run `python3 -IB check.py` from this directory using Python 3.9 or newer. Only the standard library is used. The finite systems are solved by rational elimination, including the zero-mode constrained Poisson equations. The shuffled orders test the algebra even beyond the schedules needed for this model. Results are in [check.txt](check.txt). The finite tests cannot prove the infinite-volume statements.

The official Lean checker concerns a different fixed quartic chain. No formal solution of that benchmark is supplied. Its invocation is recorded in [log.md](log.md).

Denis Titov (DTitovAI), with OpenAI Codex. Text and data under CC BY 4.0, code under Apache-2.0.

[An explicit nonmixing sample with conductivity 2/11](heterogeneous.md) · [second finite calculation](heterogeneity.py) · [output](heterogeneity.txt) · [registered checker output](check_output.txt). Run python3 -IB heterogeneity.py for the additional finite tests.

## Scope and comparison

Partial result. [Purohit, two-reservoir theorem, part (c), source label thm:res](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.tex#L167-L174) already gives the stationary local Gibbs coupling estimate $O((T_+-T_-)^2/L)$ in mean square for equal strips. His proof counts visits of backward paths, an antecedent of the argument at (13). The extension here allows spatially varying strip laws, with the local Gibbs statement restricted to reflection-symmetric partitions. Fourier conduction for the pinned anharmonic chain remains open.
