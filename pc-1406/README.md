# PC-1406 · Exponential passive qubit storage with exponentially decaying equilibrium conditional mutual information

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1406) · [Proof](proof.md) · Proposed full solution

I construct a six-dimensional finite-range commuting lattice family with fixed interactions and a primitive single-site thermal bath at inverse temperature one. After encoding in a specified metastable sector, a qubit survives for time $\exp(cL)$ with failure at most $\exp(-cL)$ and only a final recovery. In the unrestricted Gibbs state of the same Hamiltonian, including all auxiliary registers, every disjoint tripartition obeys $I(A:C\mid B)\le K(1+|A|+|C|)^2\exp[-\kappa\,\mathrm{dist}(A,C)]$, with size-independent positive constants.

Proposed full answer to the existence question as stated, using conditional mutual information on scaled annular regions as the diagnostic. A four-dimensional toric code has a separate two-dimensional Ising sheet at each check. The encoder selects a rare sector whose equilibrium probability is $\exp[-\Theta(L^5)]$. The initial state is allowed to be out of equilibrium. Every spin is exposed to the same local thermal dynamics during storage, with no intervention or size-dependent reduction of rates. The proof does not establish a memory starting from typical equilibrium, an efficient preparation algorithm, robustness under general perturbations or a three-dimensional construction. The main arguments concern the sheet sectors, pathwise correction and conditional information even with partially observed auxiliary spins. The local calculations test these ingredients on small examples. Independent mathematical review is needed.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The program checks exact inequalities, code ranks and small conditional-replica and thermal-move examples. The optional [entropy test](entropy.py) using NumPy 2.3.5 can be run with **python3 -I entropy.py**. It checks all 4,096 partial traces in a small redundant model. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Brown et al., the question about weak thermal order](https://arxiv.org/abs/1411.6643) and [Hong, Guo and Lucas on thermodynamically trivial memories](https://arxiv.org/abs/2403.10599).
- [Alicki et al., four-dimensional memory](https://arxiv.org/abs/0811.0033) and [Chesi, Röthlisberger and Loss](https://arxiv.org/abs/0908.4264).
- [Van den Berg and Maes on disagreement percolation](https://ir.cwi.nl/pub/1472), [Sang and Hsieh on Markov length](https://arxiv.org/abs/2404.07251) and [Newsom and Levin on stability limitations](https://arxiv.org/abs/2610.12929).
- [Ma, Khemani and Sang](https://arxiv.org/abs/2509.15204) and [Liu, Ma and Fang](https://arxiv.org/abs/2611.36879) on thermal protection. [Related PC-257 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/70).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with literature search, construction, derivation, verification and writing. Python integer and rational arithmetic, plus NumPy for an independent finite entropy calculation.
