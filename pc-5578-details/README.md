# Fixed particle number at the quantitative LDA scale

Denis Titov · Independent researcher · [PC-5578](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5578)

**Full written solution proposed for independent mathematical review.** For every admissible density of positive integral mass and each spin multiplicity, the proposed proof gives the grand-canonical local-density error estimate with the same powers of the accuracy parameter for the mixed and the pure fixed-particle-number functionals. It leaves the constant unspecified. It does not identify the next gradient correction or assert equality of the three functionals at finite particle number.

[LLS, description after (29)](https://arxiv.org/abs/1912.10424) state this expectation after the grand-canonical theorem. [LLS, quantitative LDA](https://arxiv.org/abs/1903.04046) provides the lower bound and the fine-scale estimates for the upper trial. [Willy Nilsson, PC-5579](https://github.com/OpenRSI-Foundation/physics-commons/issues/624) supplies the precedent of encoding a mixture with some of the prescribed particles in the homogeneous thermodynamic problem.

## Revision for [#2298](https://github.com/OpenRSI-Foundation/physics-commons/issues/2298)

See §1 for the two accuracy regimes, §4.1–4.4 for (4), the entire coupling argument for (8)–(10), the net and reduction in compression for (5), and §3 of the pure fallback for exact-density rejection sampling. [DelicateNorman, #2367](https://github.com/OpenRSI-Foundation/physics-commons/issues/2367) identified the large-accuracy issue and supplied the two-regime repair. The original fallback with a bounded excess suffices here. The reviewer's stronger alternative is not claimed as ours.

## Argument

1. [Main proof](proof.md). Use a second, longer scale to handle the walls of the cells, leaving the density outside good regions unchanged until the final correction.
2. [Coupling](coupling.md). Round counts in distant pairs. The leading electrostatic term is nonpositive. Replace the random unresolved cluster at its fixed total count.
3. [Compression](compression.md). Smooth individual components and then average translations at a longer scale. This keeps the number of labels polynomial even when the ensemble is initially infinite.
4. [Pure fallback](pure.md). Construct a pure state of exactly the prescribed remaining density with a uniform rough bound. This proof also covers unbounded supports.
5. Return to §§6–8 of the main proof for orthogonality, the density correction and the direct cost.

## Checks

From the material directory use Python 3.9 or later and the standard library.

```sh
python3 -B check.py
python3 -B stress.py
python3 -B revision.py
shasum -a 256 -c SHA256SUMS
```

[Exact output](checks.txt) and [work log](log.md). The checks cover scaling, a finite law, coding, far-field signs and scalar identities. [Rounding.lean](Rounding.lean) tests auxiliary scalar lemmas with Lean 4.35.0 and Mathlib via `lake env lean Rounding.lean`. See the [local report](lean-report.txt). There is no official verdict or formal proof of the theorem here.
