# Finite-copy error bounds for Gaussian light in thermal noise

For a specified four-pair, lossy model the optimal discrimination error is between 0.478913865708 and 0.478913865887. The optimized coherent-state comparison at equal transmitted energy gives 0.483347847615 to 0.483347849374. The calculation uses one matrix per pair of lowest photon-number degrees. It bounds the omitted photon tails and the trace-norm arithmetic error. A sequence with linearly increasing cutoffs achieves the optimal modeled asymptotic exponent, with a certified gain of at least 1.5149 over the coherent benchmark. This partial result supplies a mathematical benchmark and a finite joint POVM. The hardware demonstration and measured calibration remain open. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1420). [Proof and prior work](proof.md).

Run in this directory with Python 3.12 and NumPy.

~~~sh
python -B verify.py
python -B audit.py
python -B coherent.py
~~~

[Certified quantum intervals](verification.json). [Direct small-matrix tests and exponent check](audit.json). [Certified coherent-state interval](coherent.json). The integer residuals bound any rounding from the eigensolver. Outward-rounded endpoints can differ slightly across numerical libraries. [Work log](log.md). [Public tool and test record](trace.jsonl).
