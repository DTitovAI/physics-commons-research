# PC-2621 · Counting a non-mirror surface band and locating its gap closure in an open four-orbital lattice

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2621) · [Proof](proof.md) · Proposed partial result

I give a finite-range, two-axis open family with an explicit reduction from hopping matrices to scalar complex equations. In $|E|<9$ there are exactly $NM$ levels with multiplicity for $N$ columns and $M$ rows. After removing the common transverse skin factor, exactly $N$ levels have an evanescent transverse wave for $s>1+1/M$ and none do below or at this threshold. At equality there is a linear threshold profile.

The bulk and surface loci are images under a controlled implicit map. At fixed $1<s\le 2$ the limiting Euclidean gap is between $0.69(s-1)^2/s$ and $1.31(s-1)^2/s$. I derive the finite-width crossover and both left and right profiles. The horizontal equal-modulus pair has a varying nonzero center phase away from $u=0$, so reversal of physical momentum does not pair the waves.

This is a structured family in a bounded energy window. The fixed-energy Schur complement separates, although both axis matrices change eigenbasis with energy. The half-difference of two propagation phases can have an even parameterization. The missing reflection is in the physical horizontal phase. I make no claim about arbitrary non-Hermitian lattices, topological protection, unstructured perturbations or the three high-energy auxiliary sectors. The count and gap bounds follow from the proof. Dense eigenvalue comparisons are small-sample checks only.

## Scope and earlier work

Start with the constant hopping blocks (2). Equations (5) and (8) impose both open boundaries, equation (11) selects the energy, and (9) reconstructs the wave. In the $5$ by $10$ tests there are 50 levels in the window. The extra transverse decay appears in zero, zero and five of them at $s=1.09,1.10,1.11$ respectively. Equation (10) gives the low-gap scaling in transverse labels.

The Schur complement, energy-dependent effective couplings, banded Toeplitz limits and equal-modulus roots are established tools. The rank-one end defect by itself is elementary. The part proposed for review is their controlled combination, with holomorphic finite-size labels for the asymmetric horizontal recurrence, an injective complex spectral map and count, and a transverse branch separated despite the shared skin localization. No diagonalization of a large ill-conditioned matrix is needed in the proof.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Yang and Bergholtz, Eqs. (1.1)–(1.3) and discussion on p. 24](https://arxiv.org/pdf/2405.03750) and [Xiong, Xing and Hu, non-Bloch theory in arbitrary dimensions](https://arxiv.org/abs/2407.01296).
- [Yokomizo and Murakami, non-Bloch bands](https://arxiv.org/abs/1902.10958), [Xu et al., two-dimensional asymptotic theory](https://arxiv.org/abs/2311.16868) and [Duits and Kuijlaars, banded Toeplitz limits](https://arxiv.org/abs/0704.0378).
- [Eek et al., energy-dependent isospectral reductions](https://arxiv.org/abs/2310.11988).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and tests. Python and NumPy for direct full-matrix diagonalization, scalar quantization and profile checks.
