# Review of the finite normal form

## Scope and provenance

The [catalogue](https://openrsi.foundation/openrsi-physics/commons/p/PC-009335/) allows either canonical representatives with exact parameter identifications or the realized image of a generating set of invariants. This submission uses the first option. It classifies **labelled** systems at every $d\ge3$. It does not compute a small invariant ring, count connected components or provide a practical traversal of all labels.

* [Goyeneche et al.](https://arxiv.org/abs/1506.08857) give the relation to multi-unitary matrices. We use the three square flattenings.
* [Rather, Aravinda and Lakshminarayan](https://arxiv.org/abs/2205.08842) study constructions and local equivalence. [Rather et al., §§IV–V](https://arxiv.org/abs/2212.06737) give complete permutation invariants and infinite families. Equality tests on input pairs and the known orbit cardinalities are background.
* [Qingyun Qian, #2924](https://github.com/OpenRSI-Foundation/physics-commons/issues/2924), [pinned materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ea141bcb51dedb8df181a61edbc93f0f24226bc8/problems/PC-009335-ame-orbits), gives an explicit order-four affine phase family and effective general invariant bounds. That family already has much smaller specialized parameters. The contribution here is an explicit finite normal-form construction on the whole locus. It requires neither evaluating those general degree bounds nor generating an invariant ideal.
* [Pandya, Table I and §V](https://arxiv.org/abs/2610.16673v2) supplies the order-six example and classifications on specific families. The script transcribes the table in signed two-letter notation, with the common scale removed. The order-four example is the standard affine orthogonal array.
* For adjacent work see [Oeding and Tan](https://arxiv.org/abs/2402.12542) for reduction maps and tensor normal forms, and [Zhou et al.](https://arxiv.org/abs/2402.13489) for LU tests. Here every one-site spectrum is completely degenerate. The two-site densities yield quantitative conditioning of the full orbit derivative instead.

The inventory checks also found [#3592](https://github.com/OpenRSI-Foundation/physics-commons/issues/3592) about finite cardinalities and an incidental cross-reference in [#4095](https://github.com/OpenRSI-Foundation/physics-commons/issues/4095) about a different question. No priority claim is made for coordinate slices, the inverse function theorem or polynomial perturbation individually.

## Internal attempts to falsify

1. **Continuous stabilizer.** A diagonal phase on one site could be cancelled by another. The proof removes those redundant phases first. For traceless generators the real cross Gram entries vanish for *every* pair, so even exceptional symmetries cannot cause additional infinitesimal degeneracy. This argument would fail for states with only maximally mixed single-site densities.
2. **A chart tangent at a different point.** Nonzero rank at the source alone would not suffice. The contraction estimate gives an invertible derivative at the orbit hit itself. All identifications test the derivative at the destination. The remaining stabilizer may produce duplicate points, which are removed.
3. **Spurious roots.** Real unitaries, the imaginary determinant tests, all frozen coordinates and the open minor condition must be checked together on the same tuple. Independent roots of coordinate eliminants need not be compatible. Substitution discards those tuples, and continuation from each regular tuple proves completeness. A singular component elsewhere can create extra roots but cannot erase a continued one.
4. **Actual examples.** The script works with integer pairs for $a+b\sqrt2$. Reduction to the prime field uses a verified square root of two modulo 1009. A nonzero minor after reduction certifies that the original minor was nonzero. Clearing the common nonzero state normalization does not change rank. All six pair marginals are checked directly. A missing term spoils the marginal test. Duplicating a tangent column spoils the rank test.

This is an internal verification of the construction and particular chart hits. Independent review of the all-orbit theorem is requested.
