# Scope and checks

The [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90461) and [Huai-Ming Yu's issue 3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613) ask for a bounded simply connected open domain of unit density, with no boundary regularity assumed. Vanishing on the complex circle implies vanishing on its real part, which suffices for every exclusion proved here.

## Comparison

* [N. Hovsepyan and M. S. Vogelius](https://arxiv.org/abs/2610.30329v1), Theorem 3.1, Lemmas 3.3–3.4 and Sections 4.2–4.3, supply the reflected-circle argument and exclude strictly convex domains in the regime considered here. Their scattering discussion also treats convex inclusions with equal principal coefficients. I claim no priority for the convex case. The signed hinge estimate, lattice alternative and combination with a local supporting-cap obstruction treat a different hypothesis on a single symmetrized marginal.
* [M. N. Kolountzakis and E. Spyridakis](https://arxiv.org/abs/2404.03405v1) give relevant background on Fourier zeros for polytopal regions. Piecewise linearity of the symmetrized slice length does not imply that the region is polytopal. No such inference is used.
* [M. Salo and H. Shahgholian](https://arxiv.org/abs/2106.15154) provide context on volume potentials and free boundaries. [X. Ros-Oton, Regularity of free boundaries in obstacle problems](https://www.ub.edu/pde/xros/CIME2019-obstacle.pdf) describes the Weiss method. The proof derives the error estimate for the sign-indefinite real potential directly. The cap argument uses the standard outgoing Helmholtz fundamental solution, Rellich uniqueness, elliptic interior estimates and the maximum principle.

## Stress tests

The diamond with half-width one has a triangular profile and a double zero at the perpendicular frequency two pi. Its transform is the product of two rotated sinc factors, times two, from changing variables to the sum and difference of coordinates. For center (1,0) the corresponding circle also contains a point on the positive horizontal ray where neither factor vanishes. This rules out declaring the crossing alone sufficient.

Infinite slope at the outer endpoint is allowed in the hinge representation. Local exterior access is used in (3.1), including the error term of (3.2). No sign of the real part is assumed inside the domain. The lower half-plane profile follows from the angular initial data and the differential equation. The cap test does not require a global analytic boundary. The radially slit annulus example warns against replacing local access by a global assertion about the complement of the closure.

The script checks the projection identities, a degeneracy and sample values. No sampling argument decides circle vanishing. The unrestricted case remains open here.
