# PC-1362 · What finite thermal records miss

[Theorem and proof](proof.md) · [comparison and limitations](review.md) · [development](log.md) · [selected technical records](trace.jsonl).

Use Python 3.9+ with assertions enabled. Run `python3 -B check.py` and compare with [checks.txt](checks.txt). Verify file integrity with `shasum -a 256 -c SHA256SUMS`. Only the standard library is needed.

The first check applies the full forward operator to each of two six-site marginal chains, comparing the derivatives of both logarithmic coefficients at orders zero through four. Gibbs weights are proportional to $3^{b h}2^{b(9-n)}$ with $h$ the number of high-weight active labels and $n$ the number of active labels. The second check encloses the inverse temperatures, determinant, ratio and cubic signs in Section 6. General periods, jet matching, asymptotics and the adaptive quantifiers require the analytic arguments.
