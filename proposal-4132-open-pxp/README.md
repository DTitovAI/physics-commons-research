# Open PXP chain · Solution to GitHub proposal 4132

Denis Titov · Independent researcher · 20 December 2026 UTC

For the even open chain in [Qingyun Qian's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4132), the limiting squared backward residual per site exists at every fixed interior Hamming fraction. The [proof](proof.md) gives its value in (1), (4)–(6), a positive lower bound in (9) and its two endpoint coefficients in (2). The density goes to either endpoint only after the thermodynamic limit.

My [earlier submission #4260](https://github.com/OpenRSI-Foundation/physics-commons/issues/4260) gives the interior result in [Theorem 1](https://github.com/DTitovAI/physics-commons-research/blob/563d525fde30008ce2590d627c0d23825837d576/pc-352-bulk-leakage/proof.md#1-statements). Sections 2–4 here adapt that derivation to the open chain alone. Sections 5–7 add the lower bound and the cubic and linear laws. The claims concern one backward step. The dynamics of the full chain at revival times remain open.

## Reproduction

Run the following inside this directory with Python 3.9 or later and assertions enabled. The code uses the standard library and needs no network.

    python3 -B check.py

Compare with [checks.txt](checks.txt). The finite tests in [check.py](check.py) adapt [the original finite test](https://github.com/DTitovAI/physics-commons-research/blob/563d525fde30008ce2590d627c0d23825837d576/pc-352-bulk-leakage/check.py). Integer propagation starts from physical legal strings. Exact fractions compare every configuration's weight and insertion score with the path formulas and check the residual identity in every layer. The open rightmost flip has just one prerequisite.

The separate Decimal test evaluates (4)–(6) at ten values of $q$. It replaces $c_p$ by 2 beyond a cutoff, sums the resulting geometric tail including its length variance, and compares cutoffs 28 and 42. The mean and second moment matter since the same tile can affect both the length and the move count. A separate diagnostic compares to the diagonal commutator expression described in [the earlier numerical note](https://github.com/DTitovAI/physics-commons-research/blob/563d525fde30008ce2590d627c0d23825837d576/pc-352-bulk-leakage/review.md). At the high-density end a deliberate omission of adjacent covariance tests the sensitivity of the slope. Decimal outputs are diagnostics. The mathematical limits and signs follow from the proof.

## References and scope

* [Turner et al., §VI and Appendix B](https://arxiv.org/abs/1806.10933) introduce the forward chain and the one-step error.
* [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) solve for the projected hoppings. We use their path representation and keep the fluctuations of the additional move at fixed length and move count.
* [B24](https://openquantumproblems.com/p/B24) also asks about returns in real time. This solution concerns its residual-norm component only.

See [work log](log.md), [selected technical record](trace.jsonl) and [checksums](SHA256SUMS). No dedicated checking program was listed for proposal 4132.
