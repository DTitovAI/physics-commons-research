# Internal review of the 22-visit obstruction

- **Logical direction.** The tangent calculation only exhibits admissible fits. A lower bound for an arbitrary nonlinear least-squares problem is unnecessary. The argument uses only the implication from attaining the prescribed limit to satisfying the moment equations.
- **Scale and missing frequencies.** Harmonic 1 is unconstrained as a power sum. Harmonic 11 is free until the middle Newton identities. The drift equations use time divided by a period in the certificate, a common nonzero scaling. Translations leave these equations unchanged up to a phase by the zero power sums.
- **Exceptional cases.** The zero first moment allows coincident regular polygons. The cyclotomic argument permits independent lifts of each copy. For positive first moment the phase branch at its square equal to 12 is retained. At the real collision the root count is conditional on real-rootedness, which is necessary if all visits exist. This avoids tracking a pair through a split into nonreal roots.
- **Coverage.** Signs certify brackets over whole parameter intervals. Integer endpoints are read on a common turn grid. Intervals meet without parameter gaps. The bit-mask test retains equality at both error endpoints. A true assignment must pass even when the anchor belongs to a repeated bracket.
- **Redundant test.** The second program uses a different Taylor evaluation and different subset search on the certified boxes. It is a diagnostic. The rational enclosure and coverage proof come from the first program and the mathematical arguments in [the proof](proof.md).
- **Boundary.** For 23, the vanishing first moment fails but the nonzero case does not have the same reduction. The original question asks for a minimum. This submission is a partial result.

No independent external review or machine formalization is asserted.
