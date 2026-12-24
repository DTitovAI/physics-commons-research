# Internal attempt to break the argument

The estimates are analytic. Four standard-library programs check finite identities and indexing. The [recorded output](check_output.txt) is neither a test of the open problem nor an independent review.

## Adversarial checks

- **Projection versus trace.** The denominator in the directional error uses $\|Ka\|^2$ as well as the total trace. A small second eigenvalue alone does not decide the angle. For odd thickness the use of a signed real square root vector rather than a probability amplitude requires the almost-everywhere argument in part 1. The variance can be disintegrated without a product assumption. The cut is reserved as a set.
- **Open lines.** Projecting both complementary arcs would remove the open transport. Raw intermediate levels can have $r>1$. Dropping the extra lag term in the inverse-weight inequality is generally false. In particular $h=2,r=2$ gives $1/Q=2/3$ while $1+h(1-r)=-1$. The $h+1$ moment in (2) makes the sum legitimate. Powers of zero at lag zero are treated by continuity of the zeroth power.
- **Edge counts.** The fan offset is measured in a single unwrapped arc, even when the coordinate crosses the seam. Its two ends have disjoint longitudinal ranges. Jumps occur before the last advance of each stage at the latest, so successive stages share no transverse edge. The swap rectangle can be longer in the lag than in the longitudinal variable. The induction includes those cases by concavity. Changing both endpoints introduces an absolute constant in (6), never a factor multiplying the old $Y$ inside (7).
- **A failed accumulation rule.** Bounding the average of the spikes by separate triangle inequalities at every scale would add costs of order $\sqrt m$ per scale. The coefficient in (4) has to be exactly one for the stated square-sum argument. The terminal bound has constant depending on $J$, so $J$ is fixed before the bootstrap constant.
- **Row geometry.** The full spatial winding is never used as an open-line lag equal to its period. It is split in two. The adjoint insertion is made in the raw transfer with the gauge integrations still present. Bounding a single slow charged eigenvalue would not give (11) in a large finite trace. The charge shift and normality are both used. The smallest permitted time period is three, for which $\tau=1/3$.
- **Boundaries and order of limits.** The vacuum limit holds at fixed cylinder. The rectangular extension uses local limits of tori, first at fixed integer sides. No translation or reflection symmetry for arbitrary free-limit states is required. The obstruction at small test sizes concerns one sufficient criterion and is compatible with a gap.

## Reproduction

Run each file using Python 3 with assertions enabled, for instance `python3 -I -B lags.py`. They use no downloaded data or fitted coefficients.

- [lags.py](lags.py) checks the inverse-weight square inequality on rational examples and computes the anchor coefficient vector exactly. An intentionally stronger false scalar estimate is rejected.
- [paths.py](paths.py) enumerates both ends of 43,690 paths, checks distinct edges on circular transverse coordinates, endpoint offsets, stage congestion and the full energy bound.
- [seam.py](seam.py) checks the variance identity with nonuniform slice weights and the charged fraction in finite models. Separate block examples check the two endpoint sums and Hölder by exact integer powers.
- [shells.py](shells.py) checks the period restrictions, half-arc splits, geometric scales and nested square-root accumulation. These floating-point checks on model costs do not determine the theorem constants.

Independent assessment of the transfer expansion, the scale induction and the relevance of the finite criterion to the original decay problem remains desirable.
