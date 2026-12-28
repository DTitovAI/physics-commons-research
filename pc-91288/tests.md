# Reproducing the checks

From this directory with standard-library Python 3, run

~~~sh
python3 -IB check.py
python3 -IB stress.py
~~~

[check.py](check.py) uses exact arithmetic in the ordered field $\mathbb Q(\sqrt2)$ to test 784 scalar pairs, 2401 signed two-by-two blocks and the squeezed Bell family. Only the decimal display is approximate. The ratio approaches the ceiling to within $10^{-14}$ at the last probe. See [output](check_output.txt).

[stress.py](stress.py) uses the original covariance formula. It tests 60 choices of widths and seeds for 1, 2, 3, 4, 5 and 8 modes, including correlated pure seeds and added positive noise. For each it checks the quadratic form on **all** response vectors by rational elimination, at the slightly smaller test factor $1.171572864$. This stricter factor applies only to the finite sample. A one-mode zero seed breaks the bound as expected if the uncertainty condition is dropped. See [output](stress_output.txt).

The proof for every seed is analytic. The scripts are internal checks. Neither is a platform verifier. SHA-256 hashes of the files are in [SHA256SUMS](SHA256SUMS).
