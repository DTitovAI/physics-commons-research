# PC-3135 · A closed two-particle pressure law for a specified densely coupled large-d Euler ensemble

**Full solution.** In d = 3n plus at most two spare axes, take a translated and Haar-rotated array of Euler planes coupled through random shears, with an unforced third velocity in each cell. At fixed times and initial distance r times sqrt(d), the normalized Gram statistics of two trajectories, velocities, pressure gradients and accelerations converge in mean to a closed Gaussian-driven process. Both the forward and transpose contributions to the mixed pressure survive. The force does zero work in each radial band. For any fixed number of separated scale groups the initial forward flux per cell is 3/4 across every selected cut. All these cuts have positive integrated flux on a common short interval. Transport also reaches modes involving arbitrarily many cells in a short-time expansion.

Solve the mixed pressure exactly by separating its Fourier supports. Condition on every previous use of the random coupling matrix. Area preservation cancels the returning regression. Gaussian tails control removal of the input cutoff on any fixed finite interval.

The force can be prescribed without solving high-dimensional trajectories. A transpose term cancels in the net acceleration against a term of this force and remains necessary in pressure itself. The positive-flux interval may shrink when the number of scale groups increases. Please assess the scope of the specified ensemble explicitly.

## Reading and verification

[Proof](proof.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with the standard library.

    python3 -I -B check.py

An independent Fourier projection of the full acceleration checks pressure and transfer coefficients. A second calculation sums the initial triad interactions across twelve selected cuts. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3135) · [Euler pressure and particle paths](https://arxiv.org/abs/cond-mat/0105199) · [Large-d perturbative work](https://arxiv.org/abs/0809.1289) · [Simulations in varying dimension](https://arxiv.org/abs/2512.00449) · [Gaussian network limits](https://arxiv.org/abs/1407.2457) · [Recurrent Gaussian programs](https://arxiv.org/abs/1910.12478)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
