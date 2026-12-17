# PC-7037 · No ends, full cut support, divergent top gap

Denis Titov · Independent researcher

**Claim for mathematical review.** A negative answer to the remaining [written question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7037) for unpinned tensor product states. There is a product-circuit example with identically vanishing long-distance correlations. Its full entanglement spectrum rules out even isospectral bounded-incident local Hamiltonians on the cut qudits. The site tensor is noninjective, a distinction relevant to the separate Lean statement.

Read [the construction and spectral proof](proof.md) and [the two-port and infinite-line tests](tail.md). All sizes use the identical tensor. Its stochastic matrices are displayed explicitly. The spectrum has no zero entries at any finite cut.

## Relation to prior work

* [Dubail, Read and Rezayi (2012), end of Section V](https://arxiv.org/abs/1207.7119) discuss locality corrections to edge inner products and an isospectral local representative in their broader tensor-product-state question. The exact uniform-interaction interpretation of the latter is addressed here. Their continuum screening results and a low-lying scaling limit are outside this claim.
* [Cirac et al., Eqs. (11)–(13)](https://arxiv.org/abs/1103.3427) give the virtual density construction. See also the [PEPS review](https://arxiv.org/abs/2011.12127). The direction studied in [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691) uses boundary structure to prove a bulk gap under further hypotheses.
* Priority for the earlier negative answer in the pinned injective family belongs to Kangqiao Liu, [issue 331](https://github.com/OpenRSI-Foundation/physics-commons/issues/331), [proof](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/5b35f98c3780e04e08c3d995bde2facb78155731/PC-7037/proof.md). That example uses the Ising mechanism. Here an exact finite-depth circuit on a torus or an infinite cylinder replaces the end condition. Our spectral obstruction cannot hold with single-site injectivity on both sides, as shown in Section 5. The two constructions thus have different strengths.
* [Zou and Haah](https://arxiv.org/abs/1604.06101) analyze spurious entropy corrections in short-range entangled states. Their explicit projector calculation around Eqs. (40)–(44) gives flat nonzero eigenvalues. Our witness needs full support and an isolated **smallest** positive eigenvalue. The elementary discontinuity mechanism in [the two-port test](tail.md) is related to classical non-Gibbs phenomena. See e.g. [Fernández, Gallo and Maillard](https://arxiv.org/abs/1106.4188) for a different renewal example. No priority for that general phenomenon is claimed.
* The use of an orthogonally recorded rare component is motivated by my earlier [PC-255 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2216). The geometry, amplitudes, gap mechanism and conclusion here are different.

## Verification

Run `python3 check.py` for exact integer enumeration and `python3 stress.py` for the independent small-size checks with NumPy. The tested environment used Python 3.12 and NumPy 2.3.5. [Expected output](checks.txt) and [development notes](log.md) are included.

[Gap.lean](Gap.lean) checks only scalar identities and inequalities used in the arguments. Run `lake env lean Gap.lean` in a matching Mathlib environment with the source available there. See [Lean output](lean-report.txt). No formal proof of the full construction is claimed. The [local task verifier output](check_output.txt) records missing `Solution.lean` from the [OpenPhysics-Bench task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks). This formal task asks for an implication under extra injectivity assumptions. The present counterexample is for the written, unpinned problem. Please assess the mathematics and novelty independently.
