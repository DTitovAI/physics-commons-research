# Scope and internal checks

## Relation to the question

This is a partial result on [Huai-Ming Yu's PC-90451](https://github.com/OpenRSI-Foundation/physics-commons/issues/3583), concerning [Conjecture 1.2(b)](https://arxiv.org/abs/2307.14286). The disk is chosen by perimeter and the Robin parameter is held fixed in each comparison. The [equal-area theorem](https://arxiv.org/abs/2610.34320) supplies the phase construction and a comparison under a different constraint. Its common-area disk need not have the required perimeter. The [exterior threshold result](https://arxiv.org/abs/2511.09490) and the [proposal's note](https://github.com/hmyuuu/OP/tree/ba47daf2c5d6b4db4598e77ec53181f3f98f98ef/research/OP-0004-exterior-robin-eigenvalue) explain why one fixed nondisk is easier to compare sufficiently near the threshold. The local assertion here has a single shape neighborhood for all couplings. The strong-coupling assertion has a single onset over the entire smooth convex class at unit scale.

## Attempts to break the comparisons

1. Concentrating curvature can invalidate an estimate involving its supremum. The proof uses nonnegativity, total turning and closure. In the index lemma the possible concentration point of the negative part of a measure is retained until the closing first harmonic eliminates it. Merely bounding the mass would give only boundedness of the scaled variance.
2. A negative diagonal trial does not by itself compare second levels. Checked the determinant through the mixed entry, including the case of variance tending to zero faster than any power. The argument needs no lower bound on the variance except nonvanishing.
3. Near the threshold the uncorrected mode fails on a threefold graph. The positive sideband lowers the form there. Mode two requires selecting a real member of the split doublet. The first harmonic is removed by centering, the constant mode by the exact perimeter condition. Integration by parts in the remainder estimates is needed for arbitrarily high angular frequencies.
4. In the numerical family the curvature is the Poisson kernel at double angle. Half-turn symmetry closes the curve. The test compares the full energy and its integrated form. Those illustrations do not test the compactness lemma or yield a universal threshold.

The global normal chart used for the strong result can fail for nonconvex obstacles. A cutoff error independent of the angular variance would be insufficient near the disk. General convex obstacles at bounded coupling also require a different comparison. No independent check of these results is claimed.
