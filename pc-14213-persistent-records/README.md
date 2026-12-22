# PC-14213 · Persistent binary records at growing depth

**Partial result for [PC-14213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/).** For $m$ ordered binary events followed by a final test, assume the chosen bit records commute and each persists through every later event. For each bit, bound its mean decoding error on its original family by $\epsilon$. For probabilities to add uniformly over all systems and all merged coarse events as $m$ grows, the sharp criterion is $2^m\epsilon_m\to0$.

* [Proof](proof.md) gives both orders, including the lower construction with two exactly decoherent alternating families and conditional full-label accuracy. Grouping error strings by the first mismatch removes a length-dependent loss.
* [Unequal budgets](budgets.md) gives a separate uniform factor-two bound and a realization with one last bit for errors tested sequentially.
* [Isolated versus sequential error](isolated.md) characterizes precisely the three possible error probabilities for two binary measurements.
* [Sources, prior results and tests of the assumptions](review.md) includes the comparison with #2818, #4172 and #4242. [Work log](log.md) and [selected technical record](trace.jsonl) document development.
* [Expected test output](checks.txt) and [file hashes](SHA256SUMS) support reproduction.

Run from this directory with Python 3.9 or later and assertions enabled. Only the standard library is used.

~~~sh
python3 -I -B check.py
python3 -I -B isolated.py
python3 -I -B law.py
~~~

The first script checks the projections and original families by direct matrix operations in dimension three, then checks conditional errors and the contribution of the added classical block by its probability law. It tests one binary identity and a ternary control using rational arithmetic. The second script tests the reflection realization of the three errors. The third uses integer amplitudes and rational comparisons. These are internal tests. This problem calls for expert review.

Prepared by Denis Titov (DTitovAI) with OpenAI Codex assistance in the derivations, writing, checking and source comparison. Text and data under CC BY 4.0. Code under Apache-2.0.
