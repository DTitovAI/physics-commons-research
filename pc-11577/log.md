# PC-11577 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The universal yes/no assertion in Hedenmalm, §7.1, Conjecture 7.1.2 cited on the card. A negative answer means failure of the proposed equality at an admissible fixed power. Classification by exponent is a separate question.

No earlier submission for PC-11577 was found in the checked catalogue, solution register or open and closed submission texts. Related [#7300](https://github.com/OpenRSI-Foundation/physics-commons/issues/7300) and [#7314](https://github.com/OpenRSI-Foundation/physics-commons/issues/7314) transfer a fixed-exponent density between geometries. They do not compare the present lattice shapes. The single-cell setting in [#7202](https://github.com/OpenRSI-Foundation/physics-commons/issues/7202) is also different.

## Derivation and tests

The large-power comparison started with isolated peaks versus a thin band. Half shear cancels the first angular harmonic. Maximizing first in the transverse variable produces an angular term of order h exp(−2πh). Its balance fixes the leading height of a good cell. The upper proof uses finite-order sublevel estimates in compact families and separates the two harmonics in the cusp. For a finite witness an exploratory convolution led to a first test with an incorrect guessed upper bound. Direct samples located the scores and two integer implementations established strict intervals including all truncation errors.

The first program groups Fourier coefficients by residue. The second uses 32 equally spaced heights and bounds the relative aliasing by 1/1000. Their respective exponential enclosures use a Taylor series and rational binomial bounds. Both use the weighted theta series. These are internal checks. Sections 4 and 5 give a separate analytic argument.

## Scope check

The counterexample refutes the proposed general equality. The large-power optimum is for periodic weighted moduli with one simple zero per primitive cell. We leave open the first failure exponent, the classification for other β and the sharp unrestricted optimum. The argument leaves β = 1, 2 untouched.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.
