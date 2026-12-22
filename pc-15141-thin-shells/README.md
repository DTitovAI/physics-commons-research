# PC-15141 · Two populations in one microcanonical shell

**Denis Titov · Independent researcher**

[Proof](proof.md) · [Scope, sources and internal audit](review.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15141) · [Earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4284)

The proposed negative answer concerns the requirement of a guarantee for every discretization and every allowed subextensive window. Given any noncommuting finite pair, an admissible spectral density and a prescribed vanishing half-width, construct a sequence with two groups of asymptotic proportions one half and separated system-observable averages in a single sector. The outlier fraction stays positive. All final couplings are nonzero. The result does not address a uniform positive lower bound on the width.

The argument combines a uniform high-temperature contrast, a lattice count with two auxiliary types, and continuity of finite-rank spectral projections. See [the comparison](review.md) with [Trushechkin et al.](https://arxiv.org/abs/2110.01671) and [Ptaszyński and Esposito](https://arxiv.org/abs/2404.11360).

## Reproduction

Read Sections 2–6 of [proof.md](proof.md) for the limit argument. No official checking program is specified. With Python 3, NumPy and SciPy installed, from this directory run

```sh
python3 -I -B check.py
```

The first part counts finite windows with exact integer arithmetic and checks two deliberately incorrect multiplicities. The second part diagonalizes two small occupation truncations before and after a perturbation. [Sample output](checks.txt) was obtained with NumPy 2.5.5 and SciPy 1.18.1. Numerical output can vary slightly with the linear algebra library.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)
