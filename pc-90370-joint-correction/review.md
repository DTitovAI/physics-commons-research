# Scope and internal review

## What changes

[Zhao et al.](https://arxiv.org/abs/2611.07388) bound the exposure for one global laser in the perfect-blockade regime. I use the comparison value from the problem statement and do not recertify their global result. For context, [Jandura and Pupillo](https://arxiv.org/abs/2202.00903) study gate time, a different objective.

[Zhang and Cui's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3314) and their [pinned proof](https://github.com/DelicateNorman/two-site-rydberg-exposure/blob/c146ce11fb09de385570f21e85a1a1302ea41467/proof.md) supply the equations, the uncorrected overlap and its derivative. They prove a weighted floor of 2.480079367706997… with the root mean square of the two laser magnitudes as weight. The present proof changes the potential by a joint-amplitude term, reserves a positive multiple of the single-excitation imbalance and uses the **maximum** laser magnitude. The two weighted statements can both be used. The new comparison of unconditional lower bounds is for $C$ itself. I make no inference of a stronger root-mean-square weighted floor.

## Attempts to disprove the result

- Differentiate the two products in the doubled direction from the equations. In the correction the contributions from $G$ and from the conjugate arms have opposite signs. A finite-difference check using direct evaluations of the original products includes independent phases and cases in which one control vanishes.
- Check the symmetric-arm maximum for the coefficient sum on the whole interval, without assuming symmetric dynamics. The bound on the derivative comes from per-site caps. The inequality is homogeneous in their instantaneous maximum, including when both are off.
- Division by an excitation population only occurs in an auxiliary calculation on strictly positive populations. The final inequality has a continuous extension at fixed cell parameters. A cell crossing is handled by the chain rule for a Lipschitz primitive.
- The rational proof checks a full interval by a supporting line. It makes no assumption that a numerical minimizer is global. The second set of real test states in [ceiling.md](ceiling.md) limits any attempt to raise the claimed number to the benchmark just by tuning one constant.
- [stress.py](stress.py) tested 30,201 states. The maximum observed ratio for its 256-cell diagnostic was 0.999863 to six decimal places. The proof uses the 4096-cell rational lower bound and the analytical inequalities.

These are internal checks. The main remaining question is whether a reachable trajectory can pass below the global floor.
