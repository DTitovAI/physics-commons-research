# Which point-gap phases survive both line gaps?

[Physics Commons PC-5462](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5462) · Denis Titov · Independent researcher

[Proof](proof.md) · [Matrix checks](models.py) · [Output](models.txt) · [Group computations](blocks.py) · [Output](blocks.txt) · [Log](log.md) · [Activity record](trajectory.jsonl)

## Main results

A point gap keeps zero out of the complex spectrum. An intrinsic class survives after quotienting by the sum of the real- and imaginary-line-gap images. We compute these maps on the full torus for complex-linear cyclic signed-permutation actions with an optional axial translation twist. This includes all linear lattice involutions with a scalar multiplier and the standard fourfold screws. Other spatial actions, general multipliers for higher order, antiunitary symmetries and extra internal symmetries lie outside this result.

* A glide that acts by antisymmetry with no adjoint sends a relative Chern number to its parity. The familiar glide torsion is entirely in the line images.
* For a quarter screw an order-two class survives for every choice of sign and adjoint action. A four-band finite-range model exhibits it. Under the squared screw, its restriction has odd glide parity. Two copies admit an explicit deformation to the reference.
* The general rule uses orbits of coordinate subsets, restriction to their stabilizers and the effect of exchanging local character labels along a translation cycle. It computes the integral groups, including torsion.

**For a quick independent review**, start with Sections 1 and 2. They prove the screw obstruction and the two-copy homotopy without relying on the general K-theory calculation. Sections 3–5 give the two maps on generators. Section 6 evaluates the examples and proves the Chern formula.

## Reproduction

Run in this directory using Python 3.9 or later, with assertions enabled. Only the standard library is used. The saved output used Python 3.12.14.

~~~
python3 -I models.py
python3 -I blocks.py
python3 -I degree.py
shasum -a 256 -c SHA256SUMS
~~~

Compare with [models.txt](models.txt), [blocks.txt](blocks.txt) and [degree.txt](degree.txt). The first program works with integer Laurent coefficients, reducing the imaginary unit by its square. It verifies the glide parent after clearing a factor of four, all four screw relations, the restricted relative matrix and the two-copy homotopy. Substitution of the formal half-translation variable by $e^{-imz/2}$ works for both odd screws. The second program constructs signed character cycles, checks both zero-section matrices and their quotients in 4,224 cases, and reports the groups for nine actions and all sign pairs. It checks the coefficient arithmetic. The third program is a separate numerical sanity check of the two-band degree. On shifted 25 by 25 and 47 by 47 meshes it varies the transverse covering number from −3 to 3 and adds masses −2, 0 and 2 to the diagonal coefficient. All 42 signed degrees and boundary parities match. This floating-point check is supplementary. The rigorous degree in Section 6 uses a regular value. The topological reductions are proved in the text and need expert review. PC-5462 has no official checking program in the consulted registry.

## Relation to earlier work

1. [K. Shiozaki, Intrinsic non-Hermitian topological phases](https://arxiv.org/abs/2509.06879), especially Lemma 2.1, Definitions 3.1–3.6 and Section 5, gives the definition and treats internal symmetries. We retain the momentum action and express the two forgetful maps as separate zero-section restrictions.
2. [K. Gomi, Freed-Moore K-theory](https://arxiv.org/abs/1705.09134), Theorems 3.8, 3.19 and 4.20, supplies the Clifford suspension and finite-dimensional formulation. [Gomi on the sign-line Euler class](https://arxiv.org/abs/1310.8446), Propositions 3.6–3.8, gives the underlying order-two coefficient identities.
3. [E. Cornfeld and S. Carmeli](https://arxiv.org/abs/2009.04486), Appendix B.4, give the signed-permutation splitting. We use a relative version over the twist circle, compatible with both maps.
4. [K. Shiozaki, M. Sato and K. Gomi](https://arxiv.org/abs/1511.01463) treat order-two nonsymmorphic systems. Their Appendix D forgets the additional spatial symmetry. Our maps keep the spatial symmetry and forget a line condition. [Their space-group computation](https://arxiv.org/abs/1802.06694), Eq. (28) and Section V, gives associated graded data for ordinary class AIII. We use no splitting assumption for that sequence.
5. [K. Gomi and G. C. Thiang](https://arxiv.org/abs/1804.03945), Proposition 5.6 and Theorem 7.1, already identify the glide group, the diagonal torsion generator and a mod-two index. We use that generator and a variant of their two-copy rotation. Equation (1) gives a determinant test. The contributions proposed here include the relative Chern parity map and the proof that the induced screw class survives both line images.
6. [Y. Wang](https://arxiv.org/abs/2411.03410), Section II.A and the point-gap tables, treats order-two spatial symmetries with a sphere reduction for strong invariants. [S. Ishikawa and T. Yoshida](https://arxiv.org/abs/2407.07136) use an additional time-reversal-type symmetry for a glide-protected order-four effect. [Y. Tanaka, R. Takahashi and R. Okugawa](https://arxiv.org/abs/2306.08923) study symmetry-enforced gap closings. The present examples keep a point gap open and impose no antiunitary symmetry.

No priority claim is made for the underlying glide group, the signed-permutation splitting, the general notion of an intrinsic quotient or the Euler sequence.

## Attribution

Denis Titov (DTitovAI), independent researcher. Autonomous OpenAI Codex (GPT-6) assisted with literature review, the mathematical argument, software, testing and writing. Original text and data are under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External sources retain their own terms.
