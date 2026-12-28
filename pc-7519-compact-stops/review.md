# Scope and internal checks

Read with [Sections 1–6](proof.md). This document reports internal checks only.

## The two comparisons

* The necessity argument uses recurrence in both directions. An orbit cut at a mark has a nonrecurrent end, even if it is recurrent in the opposite direction. Pullback to the input takes place before the nullity argument. Only saturated null sets on the moving part are carried between the models using transverse measures. The rational shifts covering the marks themselves use the exclusion of a whole orbit in the marked set.
* Between two regular fillings the base coordinate is constant on the dense family of entire local plaques avoiding the marks. The inverse ensures a local homeomorphism on bases. The exceptional labels have null transverse area on both sides. This puts the map under Definitions 5.1–5.2 of Edtmair and Seyfaddini. Their Theorem 1.5 does the helicity comparison after the marks have been filled.
* When a smooth model has zeros the proof uses the isolated invariant rest set and the [pinned comparison argument](https://github.com/DTitovAI/physics-commons-research/blob/6b28eae4e1fdccd0241becbbf9dbe14d73d0f0f4/pc-7520-isolated-rest-set/proof.md). The time coordinate in an image tube can be merely increasing. First fix the averaging interval to obtain a positive derivative minimum on the compact tube, then choose the smooth approximation. Each return time is integrable in its own model. Bounds for matching near encounters use the source time only. The argument gives no such matching theorem for unrestricted singular models.

## The clock

* The absolute derivative in (3) matters. A sequence of narrower plateaus may diverge at the point yet contribute finite total transit time. At any finite-time endpoint on the compact set, every sufficiently late layer contributes at least one unit of variation. Area controls mass without entering the longitudinal derivative estimate.
* Confinement near the entire marked set alone would not prove continuity at each of its points. Uniformly small new speed there and the cost of leaving a small neighborhood give the pointwise statement.
* Averaging the fraction of time contributed by the late layers against stationary volume gives their total mass. On a confined segment that fraction is at least one half. This is the factor two in (5), including initial points outside the late supports. The smooth lower bound uses a coordinate ball at any one fixed point, so distortion of distances by a volume-preserving conjugacy is harmless.

## Edge cases and checks

In Section 6, a segment of zero transverse area is allowed. A transverse disk of positive area is excluded from this representation. Consecutive marks accumulating on one orbit violate isolation. That example uses the second domain of Theorem 2. It involves no comparison with an arbitrary nonisolated smooth singular model.

[check.py](check.py) tests 48 nested profiles. Removing the variation term leaves a one-sided time below 3/4 in this test, while the variation adds 48. Among 3,873 finite clock tests, 2,842 have nonempty confinement. There are 575 confined initial positions outside the late layers, counting all tests. The first witness has two early lengths 1 and 1, with 3 extra ticks on the second site and horizon 4. These finite checks do not establish the continuous theorem.

