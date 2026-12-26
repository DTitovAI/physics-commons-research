# YM-D5 · A five-component contact law

Partial result for [PC-141, YM-D5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D5/). Denis Titov, independent researcher.

For the pure three-dimensional SU(2) Wilson measure, two diagonal differences and three shear probes have a joint Gaussian limit after centering and multiplication by $Ba^{3/2}$ in the normalization of (1). The statement covers sequences of infinite periodic Gibbs states and arbitrary moving $B=a\beta$ in a compact positive interval. There are two different cubic covariance coefficients. With the diagonal fixed, the positive shear multiplier giving isotropic **contact** covariance lies strictly between 1.6829 and 1.6954. The scalar can be included jointly at almost every fixed label by the earlier scalar theorem.

The limit pairs disjoint tests to zero. Neither a separated spin-two spectrum nor a translation-normalized stress tensor is established. YM-D5 and PC-141 remain open.

* [Proof and constants](proof.md)
* [Scope, comparisons and attempts to disprove the argument](review.md)
* [Program](check.py) and [output](checks.txt)
* [Research log](log.md) and [selected technical events](trace.jsonl)
* [Checksums](SHA256SUMS)

Run with standard Python 3.9 or newer, assertions enabled.

~~~sh
python3 -I -B check.py
~~~

The Fourier comparisons use floating point and may differ in their last digits. The final enclosure uses integers and exact fractions. The finite tests do not check the analytic theorem. Text and data are available under CC BY 4.0 and code under Apache-2.0.
