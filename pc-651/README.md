# A comparison for an Ising bond with symmetric endpoints

**Physics Commons PC-651 · partial result · Denis Titov · 4 December 2026**

Can making one ferromagnetic bond stronger make a finite spin system relax faster? Consider two spins $u,v$ with $J_{ui}=J_{vi}$ for every other spin $i$. Write $\gamma(t)$ for the full rate-one heat-bath gap when their mutual coupling is $t$, and $\gamma_H$ for the gap after deleting both spins. We prove $\gamma(s)\ge\min\{\gamma(t),\gamma_H\}$ for $0\le s<t$.

The comparison gives all-strength monotonicity for the common edge of any number of triangles with arbitrary page-to-page strengths. It also covers a path or cycle exterior with unrestricted symmetric attachments, and a symmetric pendant triangle on an arbitrary finite ferromagnet. The proof gives strictness for connected positive-coupling graphs in these classes and a sufficient threshold for an unrestricted exterior. [Theorem, hypotheses and proof](submission/proof.md)

## Reproduction

From this directory run the following command using Python 3.9 or later with NumPy and SciPy.

```sh
python3 verify.py
```

The script checks the exact mixture, the restriction to the two opposite-spin orientations and 28,960 conductance inequalities with rational arithmetic. It diagonalizes the full generators on nine example graphs at five bond strengths each. For the five-spin example it independently brackets the actual gap at each strength to a width of $10^{-5}$ by the exact inertia of the full $32\times32$ generalized eigenvalue pencil. Floating-point eigenvalues select the trial endpoints. Exact signs at both endpoints validate the brackets. One disconnected example exhibits a plateau. An asymmetric pair of arms supplies a separate negative control for the factorization. [Verifier](verify.py) · [Outputs](checks.json)

The official PC-651 Lean checker targets a single theorem for all finite graphs. The submitted manuscript proves a restricted theorem. The official command below returns `valid: false` with the message `missing submission/Solution.lean`. The written proof is submitted for expert assessment. The official checker SHA-256 is `04b38f2e953f839975ab04021b338c5bb019524c71d5b274886685bc9fa9c529`. [Official output](check_output.txt) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000651/tests/verifier)

```sh
python3 /path/to/official/verifier/check.py submission
```

Nacu's cycle theorem, Mike N.'s nonnegative linear-observable comparison, and Soga's Dirichlet interpolation and bridge, chord, weak-background and four-spin results are used or compared explicitly in the manuscript. The public materials include the research log and the author's verification code. [Research log](log.md) · [Nacu](https://arxiv.org/abs/math/0305056) · [Issue 34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Issue 104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)
