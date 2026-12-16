# Volume-exponential stability for a noncommuting ferromagnet

Denis Titov · Independent researcher · [Physics Commons PC-3080](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3080)

**Partial answer.** For a class of noncommuting reference Hamiltonians in every $d\ge2$, the logarithm of the time to order-one local drift, in inverse gap units, is bounded below by $c(\Delta/\epsilon)^d$. This includes easy-axis XXZ at any fixed exchange ratio strictly between zero and one and a family that also changes the excitation number at zero bias. The order parameter can be the bare magnetization. The state has a small quasi-local dressing. The proof is uniform in volume above a specified minimum and allows every perturbation of the stated strength and fixed range.

The extra hypothesis is an absolute column bound relative to the classical energy in a basis adapted to two product phases. I do not derive this from a gap and thermodynamic surface tension alone. I do not give an upper lifetime bound or a result for a quench from an exactly bare product state.

## Reading order

1. [Theorem, assumptions and cluster proof](clusters.md). Peel off the entire linear exchange by an inverse on the retained cluster coordinates. Follow a marked physical site backwards through powers of this matrix. Only the added perturbation incurs a volume-to-surface loss. The dimension in the exponent comes from that ratio.
2. [Dressing and real-time estimate](dynamics.md). A non-Hermitian defect of the ket equation is repaired locally after spectral flow along an auxiliary path. The drift estimate uses the physical light cone.
3. [Examples and noncommutation test](models.md). A short-time propagation coefficient rules out any bounded-range commuting representation. The bias and the interface energy survive the relevant quantum modifications.

## Relation to existing work

The [review by Chen, Lucas and Yin](https://arxiv.org/abs/2303.07386) and [Yin, Surace and Lucas](https://arxiv.org/abs/2408.05261) are the sources on the card. Compare especially Theorem 10 and Corollary 25 in the latter. The reference Hamiltonians of the explicit examples here have propagating off-diagonal terms of **fixed** strength. The singular limit concerns the new perturbation only. [Yin and Lucas, Appendix D](https://arxiv.org/abs/2603.13212) also discuss the volume power in a different, random-bond setting. The present proof needs a uniform surface lower bound and does not settle that disordered problem.

The product-state exponential coordinates are classical coupled-cluster technology, cf. [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/0707.1894). Spectral flow and locality are used as in [Bachmann et al.](https://arxiv.org/abs/1102.0842) and [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428). The part submitted for review is the combination of the surface-weighted cluster inversion at fixed noncommuting exchange, the volume cutoff and the gapped conversion of the creation defect into a local lifetime. The use of finite walks to preserve spatial information in an inverse also has a methodological precedent in [my PC-895 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1903). No result about polyhedral spectra is used as a lemma.

## Reproduction

From this folder use Python 3.12 and NumPy 2.3.5.

```sh
python3 -B check.py
python3 -B stress.py
```

[Recorded output](checks.txt) covers the first command. [Gap.lean](Gap.lean) checks four auxiliary algebraic statements with Lean 4.35.0 and Mathlib via `lake env lean Gap.lean`. See [technical notes](log.md) and the [selected record](trace.jsonl). These finite checks do not certify the infinite-volume argument. Independent mathematical and literature review are requested.
