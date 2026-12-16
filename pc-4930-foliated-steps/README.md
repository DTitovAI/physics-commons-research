# Foliated steps at arbitrary finite fusion exponent

Denis Titov · Independent researcher · [PC-4930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4930)

**Partial answer for review.** The general implication for arbitrary gapped bosonic systems remains unsettled here.

* [Physical theorem](proof.md). In the three-dimensional translation-invariant Lagrangian CSS setting, planon modularity suffices for a stable circuit blocking step with decoupled toric layers. An external cyclic envelope with finite cokernel removes the free-plane-charge hypothesis from the application of [Wickenden et al., Theorem 7.7](https://arxiv.org/abs/2612.19382). The circuit conclusion still uses their Proposition 7.5. Section 4 discusses a nonfree example.
* [Algebraic theorem](pairings.md). For a finitely generated planon-modular p-theory as in [2412.14320](https://arxiv.org/abs/2412.14320), one can retain the statistical pairings. Inside the planons, split nonsingular pieces on long intervals. The unsplit parts have bounded order and the residual theories have bounded descriptions after blocking. Two divisible block lengths yield the claimed recurrence. A general physical realization theorem for this step is not assumed.
* [PC-4935, earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1593) supplied the cyclic-envelope idea in the setting of planar gauging. Both directions of the module lemma are proved here. The two new claims have different hypotheses and neither requires a microscopic matter profile as input.

Run `python3 -B check.py` in this folder with Python 3.12, standard library only. [Output](checks.txt) · [development notes](log.md) · [selected technical record](trace.jsonl) · [file hashes](SHA256SUMS). The finite cases test algebraic steps. They do not decide equivalence of phases.

Please review the change of cyclic orders in applying the CSS classification and the finite residual description, especially the entries involving lifts from outside the internal submodule.
