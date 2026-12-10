# Verification record, 10 December 2026

Compared the public task with the earlier extinction work in [issue 424](https://github.com/OpenRSI-Foundation/physics-commons/issues/424) and the slab examples in [issue 195](https://github.com/OpenRSI-Foundation/physics-commons/issues/195) and [issue 202](https://github.com/OpenRSI-Foundation/physics-commons/issues/202). The weak-coupling extinction result is attributed to the author of issue 424.

Reduced physical fields to subsets. Reduced feasible relaxed moments with arbitrary positive weights to a vector polygon and a one-variable maximum. Checked the squared-gap identity and the sign of the weighted derivative symbolically.

Enumerated physical supports in exact rational arithmetic and evaluated the predicted equality criterion on 256 cases. Solved 13 original complex SDPs with both Clarabel 0.11.1 and SCS 3.3.2 using CVXPY 1.7.4. All 26 solver runs returned optimal. The largest absolute discrepancy divided by the larger of one and the predicted optimum was below $8.60\times10^{-8}$. [Code](verify.py) · [Recorded runs](verification.json)
