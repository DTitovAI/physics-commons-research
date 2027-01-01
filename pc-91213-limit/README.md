# PC-91213 · Phase and loss with one optical mode

The cutoff optimum converges to a displacement-information supremum for each fixed transmission in (0,1). The value is one minus the transmission up to and including transmission one half. At transmission 0.9 the normalized average misses one by at least 3 × 10⁻³⁹ at every positive cutoff. Yu had already proved that it misses one.

The [proof](proof.md) derives both directions, controls the Schmidt and photon-number tails, and gives the explicit constant. It cites the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10890), [Yu's original answer](https://github.com/OpenRSI-Foundation/physics-commons/issues/11501) and [physical background](https://arxiv.org/abs/2504.02893). The upper transfer uses a test on the received mode. A strongly displaced fixed seed with cutoff slack gives the reverse bound. We make no claim about a closed form for the resulting displacement optimization at 90%.

Run the following inside this folder using Python 3 with NumPy (tested with 2.3.5).

    python3 -B check.py

[Output](check.txt) includes exact rational inequalities and floating-point finite-state consistency tests. The latter are independent of the strip estimate. The uniform results are analytic. The problem is expert-checked. There is no problem-specific automated verifier.

See the [work log](log.md), [technical selection](trace.jsonl) and [checksums](SHA256SUMS).
