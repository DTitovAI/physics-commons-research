# Which spinless densities bind on the real line?

[Physics Commons PC-3712](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3712) · Denis Titov · Independent researcher
[Complete proposed proof](proof.md) · [Research log](log.md) · [Redacted activity record](trajectory.jsonl)

For $\int\rho=1$ and $\sqrt\rho\in H^1(\mathbb R)$, the proposed criterion for a binding inverse potential in the specified infinitesimal form class consists of three tests.

1. The continuous density is strictly positive everywhere.
2. The squared logarithmic derivative of $\sqrt\rho$ has uniformly bounded integral over intervals of length one.
3. On each tail, the total mass farther out than $x$ is at most a fixed multiple of $\rho(x)$.

This gives the same set of normalized profiles for every fixed finite particle number. The realizing potential depends on that number. After setting the top occupied energy to zero, a tail constant $C$ in test 3 gives an essential-spectrum lower bound $1/(4C^2)$.

The proof takes a known bounded-interval inverse theorem to the full line. It controls the occupied energy spread by an overlap argument, recovers the common distributional potential from the orbitals and proves strict binding by a weighted exterior estimate. It does not assume differentiable orbitals at singularities or a spectral gap in the limit.

## Reproduction

The argument is analytic. The project lists this problem for expert review, with no official checker. For a consistency test using only Python 3 and rational arithmetic, run from this directory

```sh
python3 check_examples.py
```

Compare with [examples.txt](examples.txt). For $1\le N\le10$ put $t=\tanh x$, $s=1-t^2$. Generate the functions $s^{m/2}P_N^{(m)}(t)$ for $m=1,\dots,N$ using derivatives of the Legendre polynomial, and normalize in $dx=dt/s$. The script checks the equations at energies $1-m^2$ for $v=1-N(N+1)s$, orthogonality, the Wronskian signs, and the reconstructed potential via

$$
vw=\tfrac12w''-\sum_i|y_i'|^2+\sum_i a_i y_i^2 .
$$

The endpoint test checks the positive coefficient of $s$ in $w$ at infinity. Thus the ratio of tail mass to point density tends to $1/2$. These examples test the identities. The existence theorem rests on the analytic proof.

## Literature and scope

* [Corso, arXiv:2504.05501, Theorem 2.3](https://arxiv.org/pdf/2504.05501) supplies the compact-interval theorem including generalized Neumann boundary terms. This is the main literature input.
* [Corso and Garrigue, arXiv:2610.30887, Section 2.2.3](https://arxiv.org/pdf/2610.30887) discuss the real-line existence question and develop inverse estimates in periodic geometry. Their solvable examples also motivate the checks.
* [Sutter et al., arXiv:2312.07225](https://arxiv.org/abs/2312.07225) address a torus. [Corso, arXiv:2607.12852](https://arxiv.org/abs/2607.12852) addresses positivity and uniqueness. [Garrigue, arXiv:2012.04054](https://arxiv.org/abs/2012.04054) studies the potential-to-ground-state map. [Garrigue, arXiv:2101.01127](https://arxiv.org/abs/2101.01127) considers approximation by bound-state densities.
* [NIST DLMF, Legendre formulas](https://dlmf.nist.gov/14.7) give polynomial background for the examples.

No matching characterization was located in the sources checked. Independent verification of both the argument and priority is requested. OpenAI Codex (GPT-6) assisted with the research, derivation, tests and writing.
