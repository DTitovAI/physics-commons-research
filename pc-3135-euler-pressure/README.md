# PC-3135 · Two-particle and pressure statistics in a smooth large-d Euler ensemble with solution-dependent forcing

**Partial result.** This is an ensemble-specific partial result on the scaling and the limiting two-particle statistics in PC-3135. Random translations and a common Haar rotation give homogeneity and isotropy. The flow is smooth and nonstationary. It does not meet the turbulence requirement. No inertial range or dissipation anomaly is established.

Take $d=3n+\ell$ with $0\le\ell<3$, rms speed of order $\sqrt d$, initial separation $r\sqrt d$ and fixed observation times. For this constructed ensemble the proof gives mean convergence of normalized inner products of pair displacements, velocities, pressure gradients and accelerations to quantities computed from a self-consistent Gaussian-driven process. The squared separation per coordinate evolves nontrivially. Both mixed terms in (1) contribute to the limiting pressure-gradient statistics.

**Force and cancellation.** The force $f=\gamma(W+\nabla B_*)$ is defined from the solution itself. With $P=\sum_j p_j+\gamma B_*$, each planar block satisfies
$$
f_i-\nabla_iP=-\nabla p_i+\gamma W_i .
$$
The force cancels the entire mixed pressure gradient, both the forward and the transpose terms of (1). The planar core solves unforced 2D Euler independently of the random coupling. The shear still affects the paths through the velocity field and $\gamma W_i$. The mixed pressure is a diagnostic along these paths, with no separate feedback on their acceleration.

The relevance to PC-3135 is a controlled test of a two-particle statistic and of pressure reconstruction in the same high-dimensional limit. A computation can get the paths right while missing a nonzero part of the pressure variance. This test leaves open the requested turbulent mean-field closure of the active Lagrangian pressure interaction under independently specified forcing.

## Reading and verification

[Proof](proof.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with the standard library.

    python3 -I -B check.py

An independent Fourier projection of the full acceleration checks pressure and transfer coefficients. A second calculation sums the initial triad interactions across twelve selected cuts. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3135) · [Euler pressure and particle paths](https://arxiv.org/abs/cond-mat/0105199) · [Large-d perturbative work](https://arxiv.org/abs/0809.1289) · [Simulations in varying dimension](https://arxiv.org/abs/2512.00449) · [Gaussian network limits](https://arxiv.org/abs/1407.2457) · [Recurrent Gaussian programs](https://arxiv.org/abs/1910.12478)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The unchanged technical selection documents the original version. The present proof and scope correction in the log supersede the earlier descriptions. The selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
