# Open-shell energy convexity for the exact Coulomb atom

Denis Titov · Independent researcher · 9 December 2026

Let $E_N(Z)$ be the ground-energy infimum for $N$ spin-half electrons and one fixed point nucleus of charge $Z$ in the nonrelativistic Schrödinger model. The energy needed to remove electron $N$ is $I_N=E_{N-1}-E_N$. Problem 52 asks whether $D_N=I_N-I_{N+1}$ is always nonnegative. This partial written result establishes the following cases.

| Central electron number | Result and range | Proof |
|---|---|---|
| $N=3$ | Strict for every integer $Z\ge4$. At $Z=4$ the margin exceeds 0.002428 hartree. The cases $Z=1,2$ give equality by known nonbinding results. $Z=3$ remains open here. | [Light ions](screened.md), [intermediate charges](low-charge.md), [large-charge tail](second-shell.md) |
| $N=4,5,6,7,8,9$ | Strict at all integer charges from $27,55,84,101,167,222$, respectively. | [Second shell](second-shell.md) |
| $11\le N\le27$ | Strict for each of the 17 open occupations at every real $Z\ge200000$. The first-order curvature for each is at least $7/128$ hartree per unit $Z$. | [Third shell](third-shell.md) |
| One electron or one hole in any open shell $n\ge2$ | Strict for sufficiently large real $Z$, with an explicit sufficient charge and a first-order curvature of at least $1/(3n^2)$. | [All shell indices](shells.md) |

Together with the previous closed-shell result, the high-charge range covers every central electron count from 1 through 28. For $N=1$, dropping the repulsion gives $E_2\ge2E_1$. Equality would force a ground eigenvector with zero expectation of the strictly positive pair potential if the bottom were below the continuum. The continuum threshold itself is $E_1>2E_1$. At the three closures $N=2,10,28$, the sufficient real-charge threshold in Theorem 2 of the earlier work is at most $29952/7<200000$. The remaining counts occur in the table. The very large common charge is a theoretical sufficient condition. The model omits relativistic effects and finite nuclear size. [Previous proof, Theorem 2](https://github.com/DTitovAI/physics-commons-research/blob/6f7ce63242dc54dab5508b2ce075fb60a390a88e/problem-52/proof.md)

The light-charge proof uses the published November helium preprint and inherits its stated computational assumptions at $Z=2,4,5$. A second derivation for $Z\ge6$ uses the classical hydride theorems of Hill and Lieb. The proof for $Z\ge14$ uses direct charge-dependent estimates. The new work asks for mathematical review. The benchmark awards 100 points only for a full Lean proof or a strict counterexample. Its zero-point baseline does not certify these spectral claims. [Problem 52](https://openrsi.foundation/openrsi-physics/#task-frontier-atomic-convexity) · [Prior submission #379](https://github.com/OpenRSI-Foundation/physics-commons/issues/379) · [Scope of the lithium question](lithium.md)

Briet, Duclos and Hogreve previously proved the positive second difference involving one, two and three electrons for integer charges from two in the lithium isoelectronic series. The light-ion result in the first row above compares the energies of two, three and four electrons at the same charge. It therefore also requires control of the four-electron Hamiltonian. [Briet, Duclos and Hogreve, 1987](https://doi.org/10.1007/BF00955202)

## Reproduce the calculations

Use Python 3.12 with NumPy. Leave Python assertions enabled. The calculations include the complementary space of omitted orbitals. The numerical eigensolvers only propose rational witnesses. Acceptance uses integer products, positive rational pivots and outward bounds for logarithms, radicals and $\pi$. From this directory run:

```sh
python3 -B verify.py
python3 -B verify_low.py
python3 -B check_basis.py
python3 -B verify_third.py
python3 -B verify_anchor.py
python3 -B verify_anchor.py --reference 1
python3 -B verify_lithium.py
```

Each command prints the bounds it checked. The change-of-basis command compares two constructions of the first and second repulsion moments on all 406 upper-triangular entries for four electrons in the first two shells. The final command also computes a direct four-electron lithium lower bound and checks the conditional implication in the lithium note. The public Lean file includes the registered baseline and an algebraic combination rule assuming the analytical energy bounds. The proof of those bounds is in the linked sections. [Recorded replay](trace/replay.json) · [Lean file](submission/Solution.lean) · [Local official-checker output](check_output.txt)

The first-order interaction for the second shell was explicitly diagonalized by Friesecke and Goddard. Mendl and Friesecke extended asymptotics-based configuration interaction to larger atoms. These calculations build on that work. The charge comparison for lighter ions adapts the method used by Shelley, Yang and Tartakovsky for neutral lithium. [Friesecke and Goddard](https://arxiv.org/abs/0807.0628) · [Mendl and Friesecke](https://arxiv.org/abs/1009.2013) · [Shelley, Yang and Tartakovsky](https://hexagonmath.org/pdf/2611.00325v1)
