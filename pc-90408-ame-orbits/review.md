# Scope, sources and internal review

## What would settle the problem?

[Qingyun Qian's proposal #3592](https://github.com/OpenRSI-Foundation/physics-commons/issues/3592) asks the full quotient question from [Rajchel-Mieldzioć et al., T5](https://arxiv.org/abs/2508.04777). A finite multi-point component count within a construction cannot settle the question. We rule out finite cardinality at two party counts across all local sizes at least four. For six and seven qutrits, an affirmative answer at either parameter pair would follow from excluding a semialgebraic arc of inequivalent AMEs away from the stabilizer orbits. Our result confines any such arc to a separated region and leaves its existence open.

## Comparison

* [Ramadas and Lakshminarayan, Table 1](https://arxiv.org/abs/2411.04096) give lower bounds by phase variation on orthogonal arrays. For $(6,6),(7,4),(7,5)$ the table gives one. The controlled product and two commuting phase certificates in [families.md](families.md) raise these three lower bounds to continuum for the full LU quotient. This is a comparison to that table, without a priority claim over all subsequent constructions.
* The graph cut criterion is standard, see [Helwig](https://arxiv.org/abs/1306.2879). [Danielsen](https://arxiv.org/abs/0801.3773) and the [later classification](https://arxiv.org/abs/1106.2428) supply small stabilizer representatives and the classification input for exhaustion within that sector. Our seven-party count accounts for all label permutations under full LU and uses the orientation constraint on projective Pauli lines. It counts the two representatives with their labelings rather than asserting 240 classes modulo permutations.
* [Miller, Section 11](https://www.lee-miller.com/qutrits) already identifies the six isolated labeled classes on six qutrits and dimension 49. Our comparison includes that dimension as a test. The phase argument also supplies a quantitative separation for both lengths, valid against arbitrary AMEs.
* [Shi et al.](https://arxiv.org/abs/2608.01011) give the seven-party constructions. [Pandya, Section V](https://arxiv.org/abs/2612.00509) treats free branch phases, including the size-six example. We use these inputs explicitly for the even sizes twice an odd number. The main proof supplies a local-rank argument and we check all seven complementary restrictions uniformly in the odd modulus. Existing deformations and existence results are credited to their sources.
* In [my earlier code calculation, Problem 8](https://github.com/OpenRSI-Foundation/physics-commons/issues/1518), grouping small errors and using permutation constraints reduced the search. Here the relative phases of **all** small errors at a given syndrome determine the linearized equations. A surviving nonlocal direction yields an exact deformation by a commuting action or by a subspace with zero compressed small errors.

## Stress tests and limits

The full local group can mix the two factors on a grouped site. The transverse Gram test pairs each variation with all products of one-site generators on that site. A count in the smaller factorized group would be insufficient. At $(6,6)$ the 720-dimensional transverse kernel is spanned by exact velocities. Only the stated 40-parameter family is asserted to vary jointly by this construction.

The [exact enumeration](check.py) checks every one of 5,040 permutations for each ordered pair of seven-qutrit graphs. It tests the line data directly and checks the two lift identities, independently of the tournament count. The first transcription of the second graph's table had three lines out of order. Direct evaluation corrected the table and the program checks the cross determinant obstruction. The permutation and dimension counts did not change.

Isolation uses all complex perturbations subject to real normalization. The separation argument uses all nonidentity Paulis on small supports, counting any repeated label only once in the lower estimate. When aligning a second state one must maximize over the full LU group before retaining that bound. Even exact local rigidity at every stabilizer representative does not exclude separate positive-dimensional components.

Please check the full-group transversality, the labeled count and the quantitative separation independently. This is a partial written solution.
