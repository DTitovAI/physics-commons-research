# PC-4160 · Ultrametricity for general overlap spectra

Denis Titov · Independent researcher

**Proposed full written solution of [PC-4160](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4160), for independent review.** In the stated mixed Ising setting with a Gaussian component on every finite cluster and an indecomposable covariant metastate, the sampled total-overlap array obeys all Ghirlanda–Guerra identities. This yields ultrametricity and the limiting Ruelle cascade law for Type II with infinitely many overlaps and for Type III.

[Proof](proof.md) · [Second pressure argument](windows.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

The hierarchy is a statement about replicas from **one** state drawn from the metastate. The weights can fluctuate with that draw. It gives no proof that the corresponding phases exist. In particular it does not resolve the nearest-neighbor Edwards–Anderson phase diagram, the law of draws from several Gibbs states, or the realization of a given Parisi distribution.

## Where to check the argument

1. The finite Gaussian tilts are polynomials of actual configurations. The configuration diagonal is one, even in a case where the pure-label Hilbert vectors have squared norm less than one.
2. The expected log normalizer per unit variance has a limit by contraction averaging. Finite coupling changes move the unscaled expected log by a bounded amount. This forces the limit to be constant by **metastate** extremality. Ergodicity of the reweighting kernel is never imposed.
3. The window limit precedes large variance. Two derivations are supplied for the recursion, using one common window and two successive windows. The Hilbert diagonal is recovered after the off-diagonal identities.
4. Only then are the known ultrametricity theorem and a finite nested-partition calculation used.

## Precedents and scope of the proposed advance

* [N. Read](https://arxiv.org/abs/2406.13071), Secs. IV B, V B–C and VI C, supplies the metastate framework, stability program, finite-overlap result and the two outstanding cases. [Newman, Read and Stein](https://arxiv.org/abs/2204.10345) gives broader background.
* [Arguin and Damron](https://arxiv.org/abs/1010.2677), Theorems 3.2 and 4.1, supplies the local stability argument for the Edwards–Anderson edge overlap. Here the presence of all clusters permits finite polynomial probes for every power of the total overlap.
* [L.-P. Arguin](https://arxiv.org/abs/0712.2338), Theorem 1.7, obtains identities from ergodic quasi-stationarity of a competing particle system. The present step is the conditional pressure argument on the covariant metastate itself, including the diffuse case.
* [D. Panchenko](https://arxiv.org/abs/1112.1003), Theorem 1, is used for ultrametricity. See also [the discussion following (2.33)](https://arxiv.org/abs/1112.4409) for identification with cascades after discretization. The point process calculation is provided directly.
* The large-component vector model in [Vijay, Kim and Lee](https://arxiv.org/abs/2610.12441) concerns a different limit. My earlier [PC-4162 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/355) uses just two random coupling shapes and concerns a frozen state. It cannot justify arbitrary polynomial tilts here.

## Reproduction and limits

From this directory run `python3 -I check.py` and `python3 -I stress.py` with Python 3.10 or later. The [reference output](checks.txt) records exact nested-partition tests. The stress tests include a mixture violating the identities and a wrong-diagonal control. [Pressure.lean](Pressure.lean) checks auxiliary scalar equalities and inequalities using Lean 4.35.0 with Mathlib via `lake env lean Pressure.lean`. See the [Lean run](lean-report.txt). None of these finite checks certify the infinite-volume proof. The public problem calls for expert evaluation.

[Checksums](SHA256SUMS) cover every other file. The UTC record is a selection of technical actions, source lookups, development notes, file writes and checks. Local identifying details are removed where indicated. This is a technical extract.
