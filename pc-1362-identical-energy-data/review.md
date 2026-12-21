# Comparison and checks · PC-1362

The [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1362) asks for microscopic criteria at a continuous spectral edge. Equation (1) exhibits the projected density, including the preparation dependence and the fast label sector. The two reset rates select which edge controls the full energy. This is an exact construction and an observation limit, a partial answer to the general question.

## Sources compared

* The earlier chain in [#370](https://github.com/OpenRSI-Foundation/physics-commons/issues/370), [#4442](https://github.com/OpenRSI-Foundation/physics-commons/issues/4442) and [#4478](https://github.com/OpenRSI-Foundation/physics-commons/issues/4478) gave positive-edge cancellation, gapless crossings and a zero/one/two crossing diagram, respectively. The single-layer decoration and cosine calculation build on that work. Here both branches are present in the same allowed dynamics, the rates can approach each other and arbitrarily long finite records can be matched exactly. No new crossing count is claimed.
* [Klich et al.](https://doi.org/10.1103/PhysRevX.9.021060) discuss the strong effect and its index. [Bera, Walker and Vucelja](https://arxiv.org/abs/2308.04557) already vary dynamics while keeping equilibrium fixed. Kinetic dependence alone would be insufficient for a new claim.
* [Teza et al.](https://arxiv.org/abs/2502.01758) survey thermal speedups. [Pomares et al.](https://arxiv.org/abs/2603.11326) study relaxation in the thermodynamic limit of an antiferromagnet. [Taye](https://arxiv.org/abs/2610.41591) gives finite-state crossing criteria using slow spectral information, including perturbation considerations. The distinction here is the exact interpolation of both thermal energies with opposite continuous-edge order and unchanged transition support.
* Targeted searches covered finite Mpemba measurements, kinetic tuning, inverse problems for thermal curves, generator uncertainty, continuous spectrum and thermodynamic limits. No equivalent joint construction was located in this comparison. Literature coverage is incomplete. No priority claim.

## Attempts to break the statement

1. Changing only label clocks cannot change the edge in (1). The two reset shifts are essential to this proof. At equal shifts both layers contribute, and the large-time limit does not commute with taking the shift to zero.
2. A single adjustable parity gives a rank-one temperature response. Keeping both, including the factor two for even labels, produces the tested nonzero determinant.
3. Dropping the ring product constraint gives incorrect finite-volume derivatives. The full-state test uses conditioned correlations $(C_d+C_{6-d})/(1+(-v)^3)$ and conditioned adjacent means, derived by weighting with one plus the bond product. It checks each marginal at unit exchange and reset, six distinct label rates, both signs, equilibrium and two other Gibbs laws. It checks the marginal reduction, not a direct enumeration of both layers.
4. A periodic reference chosen after seeing the sample list does not prove the adaptive assertion. Section 5 fixes the reference first and realizes each finite prefix by exactly periodic competitors. Matching continuous curves on an interval would contradict analyticity. The conclusion concerns a finite set of observations in an unknown-rate model.
5. A comparison at three positive times by floating point alone would be inconclusive. Section 6 uses uniform rational enclosures. The test uses positive atanh series for logarithms with a geometric tail, an exponential series through degree 68 with an absolute tail, and outward rounding. The finite-ring and interpolation checks concern distinct choices of temperature and rates.

The result needs independent expert review. In particular the example does not estimate an experimentally accessible crossover time at a tiny rate splitting.
