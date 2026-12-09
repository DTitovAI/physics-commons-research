# Exact preparation of two multipartite entangled states

Denis Titov · Independent researcher · 9 December 2026

For a register with unit-bounded coefficients on every one- and two-site Pauli term, a deterministic pulse schedule takes a product input to the exact GHZ state in $O(\log N/\sqrt N)$ time. Every qubit that mediates a gate eventually belongs to the final state. At $N=4096$ the time is approximately $0.36387438$ in the catalogue convention, with a rational proof that it is below $0.37$. The reference construction takes $\pi/4$. [Problem PC-3082](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3082) · [Proof](submission/proof.md)

For the W state, the optimal time among Hamiltonians preserving the one-excitation subspace is $\pi/(4\sqrt{2N})+O(N^{-1})$. An explicit star-shaped interaction attains this leading term, and an upper bound on the probability current gives the matching converse within the sector. The optimal exact preparation times with unrestricted controls remain open. [Derivation and finite-size bounds](submission/proof.md)

## Reproduce the checks

From this folder, with Python 3.12, NumPy 2.3.5 and SymPy 1.14.0, run

```sh
python -I -B verify.py
python -I -B check_pulses.py
```

The first program checks the single-spin loop symbolically, verifies rational inequalities for the finite comparison, tests schedule allocation at 4,118 register sizes and tests the W protocol in the one-excitation basis. The second program builds both sets of Hamiltonians on small full registers. It tests phase coherence, leakage from the W sector and sensitivity to an intentionally mistimed GHZ pulse. [Numerical output](verification.txt) · [Dated commands and digests](trace/replay.json)

The registered Lean checker asks for an exact GHZ upper bound of order $\log N/N$ and a W lower bound for **all** allowed controls. The written partial result addresses an intermediate GHZ rate and a restricted W converse. Running the unmodified checker on the submitted proof directory produced `valid: false` at the input stage because there is no `Solution.lean` proving the registered claims. The score and milestone are null. [Official output](check_output.txt) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-003082)

To reproduce that verdict, from this folder run `python3 -I /path/to/PC-003082/tests/verifier/check.py submission` with an authorized copy of the package. The two Python checks above are independent of that package.

## Sources and authorship

The construction builds on the exact spin-mediated gate in Yin and geometric phases in spin ensembles. The proof lists the benchmark and prior work on exact and approximate protocols. OpenAI Codex (GPT-6) assisted with the derivation, literature search, code and writing. [Sources](submission/proof.md#4-scope-and-prior-work) · [Work log](log.md)
