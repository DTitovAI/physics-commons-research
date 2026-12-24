# Work log

## Scope correction · 2026-12-24T18:11:44Z

**Partial result.** For a smooth stationary incompressible carrier at fixed regularization, positive diffusivity and independent white-in-time Gaussian scalar forcing, this gives an exact decomposition of the conditional variance and bounds on the fourth moment. The carrier can have memory. Calculating the turbulent exponent from independently available carrier statistics remains open.

For $0<x=r/L<1$ and positive moments the fixed-reference slope gap is at most $\log(N+1)/|\log x|$. This estimates the loss in the bracket only. No cheaper evaluation of the interval costs, verification of the terminal survival, residence and visibility conditions for a turbulent carrier, or independent prediction of its exponent is supplied.

The stopped zero mode and the operator expression for the interval cost now require (H) at exits. The direct bounds rely only on conditioning on the carrier and splitting the variance. The rerun used Python 3.12.14 and NumPy 2.5.5.

The unchanged technical selection documents the original development. This correction and the revised proof, README and review supersede older descriptions of scope. The original program reproduced the archived output exactly. These finite checks do not verify the limiting claims.

## Earlier work

23 December 2026 UTC. Technical summary of the derivation and limits.

1. Compared the carrier-based target with the measured-multiplier approach and earlier transport studies. Chose independent Gaussian source increments to obtain a positive conditional variance.

2. Kept the reversed carrier with the signed tracer distribution. A terminal geometric exit alone may be invisible to the source. Retained every local interval cost and the interval ending without an exit.

3. Bounded the joint fourth moment by the diagonal sum and its square-root sum. Checked the direction of the logarithmic inequality for a separation ratio less than one and derived a conditional single-level test.

4. Compared a constant sign with an independently restarted shear sign. In the first grid trial NumPy rejected unary minus on a Boolean mask. Moved the minus to the transformed vorticity term and reran the two resolutions.

5. Recomputed the cost after a fixed time and independently at the actual first crossings, compared with a forward propagation of every injected mode over a shorter interval, and kept finite sampling separate from the continuum identity.

The included trace is a partial record. Technical file times are UTC modification times. The program invocation and its output are recorded at verification. Source listings were checked again before packaging.
