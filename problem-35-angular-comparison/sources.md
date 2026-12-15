# Scope, sources and comparisons

This is a mathematical follow-up to [OpenPhysics-Bench Problem 35](https://openrsi.foundation/openrsi-physics/#task-lieb-oxford-finite-n), also relevant to [PC-1610](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610). The [OpenPhysics-Bench dataset](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench) was consulted locally for the task and scope. The benchmark accepts finite radial examples. It cannot verify the nonradial upper comparison in this note.

## Mathematical background

- [Talenti, Best constant in Sobolev inequality (1976)](https://math.jhu.edu/~js/Math646/talenti.sobolev.pdf), classical sharp Sobolev inequality for the Euclidean energy space. Other standard ingredients include Hardy's inequality, spherical harmonic addition, symmetric decreasing rearrangement for a nonnegative Coulomb kernel, Brouwer's theorem and elementary Hilbert space duality.
- [Seidl, Vuckovic and Gori-Giorgi](https://arxiv.org/abs/1508.01715) and [Seidl, Benyahia, Kooi and Gori-Giorgi](https://arxiv.org/abs/2202.10800) on density variation, strictly correlated electrons and the two-electron radial coupling. Section 9 uses this coupling for a single elementary lower bound.
- [Di Marino and Lelotte](https://arxiv.org/abs/2607.11440) and [Rosenzweig](https://arxiv.org/abs/2608.17155) discuss support and existence respectively. The comparisons do not require existence of an unrestricted maximizer.

## Comparison with prior work

The scope of the angular comparison differs from the finite trials in [#139](https://github.com/OpenRSI-Foundation/physics-commons/issues/139), [#768](https://github.com/OpenRSI-Foundation/physics-commons/issues/768), [#1010](https://github.com/OpenRSI-Foundation/physics-commons/issues/1010), [#196](https://github.com/OpenRSI-Foundation/physics-commons/issues/196) and [#531](https://github.com/OpenRSI-Foundation/physics-commons/issues/531). My [PC-1610 #201](https://github.com/OpenRSI-Foundation/physics-commons/issues/201) deals with radially nonincreasing profiles. Theorems 1–4 here ask how a density without spherical symmetry compares with its own spherical average.

The Problem 35 literature cutoff is 2026-11-12. This follow-up was motivated by my later [#1194](https://github.com/OpenRSI-Foundation/physics-commons/issues/1194), whose [proof](https://github.com/DTitovAI/physics-commons-research/blob/8d0603205a42df4d92eca3b4cdea0fc4a7b632d7/problem-35-radial-calibration/proof.md) and local files were reviewed before this investigation. That work proposes an explicit sharp radial value and uniqueness. Only the application identifying that value and optimizer relies on that post-cutoff claim. The angular comparison, strict separation by a simple trial, and concentration results have standalone proofs. No benchmark credit is sought for using the later claim. Submission summaries were consulted for scope. Other post-cutoff literature hits were excluded. No external authors' code, profiles or supplementary data were used.

The comparison with prior sources is limited. A determination of mathematical correctness and priority is requested.
