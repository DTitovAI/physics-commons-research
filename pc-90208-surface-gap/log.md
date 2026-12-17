# Local translation-invariant gap certificates

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90208) · [proposal 2181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181) · Work begun 17 December 2026 UTC.

[Qingyun Qian, issue 2283](https://github.com/OpenRSI-Foundation/physics-commons/issues/2283) already proposes a full proof and an error of order log(n)/n. The new target is a strict rate improvement for exactly the same hierarchy under the same hypotheses. Compare the complete proof, particularly the order of limits at a seam. If a sharper rate fails, identify the quantitative loss and avoid duplicating the convergence claim. A related method from the local bounds in Problem 15 is to retain correlations of a single feasible local state while changing the weights of the tested pieces.

## Construction

A buffer of order log(n) loses that length in a direct ratio estimate. I retained both buffers and imposed the prescribed gluing isometry on their product support. Compatible raw operations on successively larger buffers suggest a sequence of small output corrections. Arbitrary unrelated isometries on the complementary spaces would have no such bound.

The polar adjustment can disturb a bond at the boundary of a buffer. The successful estimate follows each physical bond until it enters the buffer, then sums subsequent changes. To charge the two remaining absolute errors to energy, feed the construction only the part outside the input ground marginal support. This led to the issue of how much of that part could project back into the periodic ground space.

In the ring limit each difference of successive isometries keeps its own center. The probability on that center support in the conditioned input is an increment of the same LTI defect function. An average over the input length counts each small increment only a bounded number of times after weighting. This step is where a common local state matters. It gives the missing constant overhead. After the proof I compared this mechanism with my earlier range telescoping in PC-2702. Here the difference acts on both ends of the same interval.

## Verification

Tested a positive Markov tensor with nonconstant Gram factors, including the failure of an exact interface-kernel assumption before the enlargement. Tested the number of appearances of a single jump in the defect function and the scalar implication for the ratio. The estimates do not require exchanging the ring limit and the infimum over local input states. Details in [review.md](review.md).
