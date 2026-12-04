# Exact local conversion at fixed negativity

Denis Titov (DTitovAI), independent researcher. Physics Commons PC-861, partial result, 4 December 2026.

When two parties share a mixed state, can they convert it exactly to a given second state with local operations and classical messages? For maximally correlated states of equal negativity we give a finite linear feasibility test under an assumption on the source's nonzero matrix entries. Each pair of basis labels must be connected by an edge or have a common neighbor. The coefficient matrix must also be positive definite on the correlated subspace. Both assumptions can be checked on the input. A second version allows arbitrary connected input graphs when local changes of phase make all target entries nonnegative. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-861)

The proof covers every separable channel. Every conversion allowed by the test has a protocol using a shared random choice of local permutations and phases. A family of cyclic examples gives the boundary of the graph condition. For six levels per party, a local measurement maps the state to three levels per party while preserving negativity exactly at $1/4$. No mixture of basis permutations and phases can perform this compression. A second application gives two explicit qutrit states that remain incomparable for every finite equal number of copies and with a specified class of exactly returned catalysts.

Read [the theorem, protocol and literature comparison](proof.md). Run `python3 -m pip install sympy==1.14.0` in a Python environment and then `python3 verify.py`. The script reconstructs the instruments, tests feasible and infeasible linear systems with exact coefficients, and checks the tensor identities. [Reference output](checks.json) · [Research and verification log](log.md) · [Redacted tool record](trajectory.md)

The general mixed-state conversion problem stays open. Physics Commons lists PC-861 for expert review. The included program checks examples and identities. OpenAI Codex (GPT-6) assisted with the research, derivation, literature search, writing and implementation.
