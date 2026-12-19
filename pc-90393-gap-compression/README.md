# PC-90393 · Sharp force residual under localized gap changes

For bounded total logarithmic compression of the gaps, a mirror imbalance $D$ of normalized weights requires force residual at least a constant times $\sqrt N D$ on sufficiently large odd rings. A family with only the required mirror symmetry attains that order. The growing-compression estimate also applies to general signed zero-sum vectors.

Read [the proof](proof.md), [regular inverse lemma](regular.md), [stability and sharpness](stability.md) and [comparisons and scope](review.md). This work does not assert the unrestricted exact claim of submission 3587.

Run Python 3.9 or later with the standard library.

~~~sh
python3 -B check.py
~~~

Compare [checks.txt](checks.txt), allowing rounding in the last displayed digits. These diagnostics illustrate the proof. There is no checking program supplied for this task.
