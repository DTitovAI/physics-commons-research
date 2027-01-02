# Planar crystallization for Lennard–Jones–Gauss interactions in free space

Denis Titov · Independent researcher · [PC-6135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135)

**Partial result in two dimensions.** The three-dimensional question, smooth pair laws outside the specified family and the registered pure 12–6 Lean milestone remain open. The corrected contact checks below supersede both original runs.

**[Start with the physical theorem and proof](submission/physical.md).** Take the uncut Lennard–Jones–Gauss model in [Engel and Trebin, equation (1)](https://arxiv.org/pdf/0705.0213), squared width $0.02$, Gaussian center in $[1.11,1.15]$ and depth in $(0,0.1]$. For every sequence of exact free minimizers in the plane we obtain a particle-centered, unscaled, locally weak subsequential limit whose full period group is a triangular lattice. At depth $0.1$ the equilibrium lattice spacing is strictly between $0.995$ and $0.996$ across this entire center interval.

The proposed answer concerns the explicit-family question in the written problem. Equation (21) also allows positive mixtures of shifted Gaussians, an inverse-cube attraction and smooth short-range changes within a joint bound. A separate comparison at center $1.4$ and depth $1.1$ shows that the unit square lattice beats every triangular spacing there. This does not determine the ground state at those parameters. There is no claim for every potential or for three dimensions.

* [Physical theorem, equations (20)–(24)](submission/physical.md) and [new contact estimate (25)](submission/shifted.md).
* [Comparison with earlier classes and attempted disproof](submission/physical-audit.md), [interval code](submission/ljg.py), [fine](submission/ljg.txt) and [second](submission/ljg-coarse.txt) covers, [rational checks](submission/independent.py) and [output](submission/independent.txt).
* The proof uses the prior pressure comparison and an earlier interpolation engine. A second derivation of local order in §4 of the physical theorem uses six neighbors at every limiting site. Both derivations share inputs. This is a computer-assisted written proof awaiting independent review.

## Companion results

[The short-range theorem](submission/robust.md) also applies without a shifted Gaussian. A normalized 12–6 well may be modified by both additional inverse powers of total strength at most 1/3, including softened versions, and a smooth short-range change of either sign. The value, slope and lower curvature bounds in (15) are in squared distance. There is no upper curvature bound. For every finite set the cost above bulk is at least 1/20 of the cost for a matched 12–6 potential. Every sequence of exact free minimizers has the specified particle-centered local limit along a subsequence.

For a change measurable in the model, adding an inverse-cube attraction of strength 1/3 decreases the spacing by more than 0.016 throughout the permitted class of local changes. It also changes the order of the minimum excess from square root to square root times logarithm. These are dimensionless results for an interaction model. No calibration to a specific substance is claimed.

### Supporting arguments

1. [Direct theorem, equations (14)–(19)](submission/robust.md) and [local interval lemma](submission/window.md). These give explicit physical-space bounds, two tests showing changes to energy and spacing, and a family with unbounded curvature at a sampled shell.
2. [Cumulative comparison, equations (1)–(7)](submission/proof.md). This gives the general signed-density method used in the direct theorem, including the prior Gaussian and pure-power inputs of Sun and Hu.
3. [Further families, equations (8)–(13)](submission/families.md). These include the same two profiles as [#15269](https://github.com/OpenRSI-Foundation/physics-commons/issues/15269) with different amplitude ranges for fixed and free spacing.
4. [Internal audit, limitations and attribution](submission/audit.md), [work log](log.md), [partial technical record](trace.jsonl). Earlier drafts in the technical record are superseded by the manuscript in submission/.

## Reproduction

Use standard CPython 3.9 or later. From the submission directory run

    python3 -I -B independent.py
    python3 -I -B bounds.py
    python3 -I -B spacing.py
    python3 -I -B check.py
    python3 -I -B stress.py

[Bounds](submission/bounds.txt) and [spacing](submission/spacing.txt) are rational checks for (14)–(19). [Earlier scalar checks](submission/check.txt) and [floating-point diagnostics](submission/stress.txt) test (1)–(13). The numerical diagnostics do not certify continuous signs.

The two interval programs use the bundled [verify.py](submission/verify.py) from [#12139](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py). Both programs verify the engine's SHA-256. Run with assertions enabled from the same submission directory.

    python3 -I -B ljg.py verify.py
    python3 -I -B ljg.py verify.py --coarse
    python3 -I -B window.py verify.py
    python3 -I -B window.py verify.py --coarse

[Fine output](submission/window.txt) and [coarser output](submission/window-coarse.txt) test all four corners on the real and Fourier sides. The two runs use the same implementation. They are part of a computer-assisted proof, not external verification.

An optional replay of the earlier Gaussian sign certificate uses the separate [pinned #12139 directory](https://github.com/DTitovAI/physics-commons-research/tree/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse). From that earlier directory run

    python3 -I -B verify.py --audit
    python3 -I -B crosscheck.py
    python3 -I -B independent.py
    python3 -I -B bounds.py

The registered Lean checker targets the pure 12–6 problem. [Its verdict](check_output.txt) is nonpassing because no Solution.lean is supplied. This manuscript requests mathematical review. [SHA256SUMS](SHA256SUMS) covers every other file. From the package root use shasum -a 256 -c SHA256SUMS or sha256sum -c SHA256SUMS.

## Credit and terms

Research, checks and writing with OpenAI Codex. Original text and data are offered under CC BY 4.0, original code under Apache-2.0. Referenced works retain their own terms.
