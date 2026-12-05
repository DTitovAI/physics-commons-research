# Sharp magnetic reheating at prescribed integral scale

Fix the fast-mode damping prescription, the heating limit and the wavenumber band of PC-138. Suppose the energy-weighted inverse comoving wavenumber of a primordial field is known. We give the exact greatest and least reheating possible over **all** spectra with that mean scale, and construct the spectra attaining either endpoint. There is one transition at 42.47697642533 comoving pc. Below it the most strongly heating spectrum is a single line. Above it the most strongly heating spectrum has two lines. The least strongly heating spectrum always uses the two band endpoints. [Proof](proof.md)

At 50 pc the field-amplitude supremum allowed for every such spectrum is 0.97832798757574 microgauss. If one is free to choose a favorable spectrum, the supremum is 1.23563720935249 microgauss. The stipulated heating cutoff is strict. Without a scale constraint the universal supremum is between 0.89964720151422 and 0.89964720151423 microgauss. These are consequences of the specified model and historical heating bound. [Numerical enclosures](verification.json)

## Reproduction

Run with Python 3.12, python-flint 0.9.0, NumPy 2.3.5 and SciPy 1.18.1.

~~~sh
python certify.py
python check_mixtures.py
~~~

The first command proves the numerical enclosures with 256-bit ball arithmetic. The second directly optimizes discrete spectra at five specified means in both directions. The official PC-138 checker takes the `submission` directory and checks only the unconditional bracket. It returned L3. The scale-conditioned envelopes are submitted for mathematical review. [Official output](checker-result.json) · [Research log](log.md) · [Research history](trajectory.jsonl)
