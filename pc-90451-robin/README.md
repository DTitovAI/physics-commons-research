# PC-90451

Read [proof.md](proof.md) for the two theorems and [review.md](review.md) for their limits. The proof uses no numerical premise.

For the optional diagnostics run `python3 -B check.py` from this directory. The recorded run used Python 3.12.14, NumPy 2.2.6 and SciPy 1.16.3. Do not enable optimization. The script needs no network. See [the sampled output](checks.txt). Small changes in the printed digits are possible.

For the radial graphs the value printed is the unnormalized shifted form divided by the positive second harmonic coefficient (mode 2), or by the squared positive-frequency graph coefficient (higher modes). For the curvature family the divisor is the tangent-angle variance. These are trial-form comparisons. No eigenvalue is estimated from below by the samples.

See [log.md](log.md), [the technical selection](trace.jsonl) and [file hashes](SHA256SUMS).
