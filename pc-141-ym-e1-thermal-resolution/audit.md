# Internal checks and possible failure modes

This is an internal audit, with no independent expert verification. The scripts check finite examples and constants. The analytic arguments in [the proof](proof.md) are needed for generality.

## Spectra and direction of inequalities

* At rank two and positive ratio, the lower endpoint is attained. Dropping the low-purity branch would fail above rank two. The three weights proportional to $1,1/4,1/4$ give exactly $P=1/2$ and a strictly positive gap.
* A fixed positive gap does not keep the ground probability positive uniformly in the spatial cutoff. The degeneracy test in [section 1](1-readout.md) rules out that inference even with a strictly positive transfer matrix. We make no claim that these spectra are physical Wilson spectra.
* The factor of two in (3) is necessary. For the displayed test kernel in [readout.py](readout.py) the exact deficit is $8/21$. Normalizing by the square of the one-replica partition function twice would give the wrong scale.
* The prescribed physical lengths have no cutoff-independent upper bound as the site count grows. The two periods are chosen before any measurement. The extra error from a multiplicative interval on the deficit is stated in section 1. Computing $1-P$ by direct subtraction could be unusable.

## Wilson estimates

* A time-one plaquette may involve the same link twice. The tree construction on that rectangle operates on edge labels and group words. The local trial functions use four **distinct spatial** links and require the spatial size condition. The spacelike action has four incident plaquettes per spatial link. Squaring a half-weight also gives exactly four factors there, and the two temporal neighbours give another two.
* The rank-one kernel in (5) is only a pointwise comparison tested on a nonnegative vector. The trial-state proof of (8) needs genuine positive form comparisons. They follow respectively from a projected tensor feature and a Gaussian density ratio in ambient dimension four. Comparing the two positive kernels pointwise on the cross region alone would not bound the restricted Rayleigh quotient.
* The worst band estimate obeys $(1+44\sqrt6)^2/2+\log(768\cdot44^3)<6000$. The cross multiplier $256e^{-81/\pi^2}$ is below one half. A band separation of just $8/\sqrt b$ would fail this test. The crude constants in (4) have slack even at one site. The combination in (9) uses $\log(1+\sqrt2)<1$.
* The trace upper and lower multipliers follow from opposite ends of the vacuum estimate. The direction matters. Lower bounds on the trace alone do not give the requested lower bound on $m/a$.

## Asymptotic normalization

* One site has no Gaussian link integral and leaves exactly the four-holonomy integral. The density for both central signs is $1/\pi^2$ per vector before the angular Jacobian. Taking only the positive scalar sign without compensating would lose a factor of sixteen. The factor $1/4$ is the logarithmic radial length. Both the normal-bundle and largest-column computations in [section 5](5-asymptotic.md) give $1/(8\pi^2)$.
* [trees.py](trees.py) builds the ordinary curl with all incidence cancellations. On eight shapes including loops, parallel links and unequal sides, it checks a unit triangular minor, six centered seam products in the curl image and the determinant $v\tau^2$ by integer elimination. Removing one nonzero row changes the latter. A rectangular example of 24 sites has 69 free columns. The code computes the tree count from the graph Laplacian separately.
* [constants.py](constants.py) includes a numerical integration in the four pivot charts. The value tends numerically to $\pi^2$ as the grid is refined. The proof uses the area identity, not numerical extrapolation.
* Neither the inverse word bounds nor the tube estimates in (11) claim uniform asymptotic remainder control. Substituting varying volumes in the equivalence (11) is unjustified. The schedule uses only the volume-explicit estimates. In particular (10) does not follow merely from an asymptotic at fixed shape.
