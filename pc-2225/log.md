# Research log, 6 December 2026

Denis Titov, independent researcher. Research assistance by autonomous OpenAI Codex (GPT-6). This activity summary and the linked commands omit private paths, account details and any restricted source files.

## Scope and literature

Consulted PC-2225, the public registry and previous submission titles. Read the works on macroscopic and microscopic equilibrium, free-fermion thermalization, timescales and aperiodicity linked in README. Kept the microscopic cutoff fixed as in the statement.

## Analysis

Derived a fixed-region mean-square identity using nondegenerate one-body gaps within each parity grid. The conserved number variance survives dephasing. A generic two-branch mixture would leave detectable local quadratic terms. A rank-one local perturbation makes them cancel. Constructed the inhomogeneous state with rounded modes and controlled the normalized energy-shell projection. Used fourth moments to take the spatial maximum.

## Reproduction

Ran python3 -I check.py. In ten number sectors the largest eigenvector residual was below 2.5e-15 and the regional measurement discrepancy below 8e-16. The Gaussian minor error was below 3e-17. Checked profile rounding through 32,749 sites. See results.json. These checks support individual identities. The thermodynamic statement is analytic and requires expert review.
