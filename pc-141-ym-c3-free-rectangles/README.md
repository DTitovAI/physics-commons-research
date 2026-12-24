# YM-C3 · SU(3) Wilson rectangles at weak coupling

Partial mathematical result for expert review. [The statements](proof.md) give the precise classes of limits. The force window $R=o(b^{1/64})$ concerns time-first free limits. The area result has a separate unverified hypothesis.

Read [box filling](1-fill.md), [energy tails](2-energy.md), [uniform upper estimate](3-upper.md) and [static energy and force](4-static.md) in order. The [area test](5-flux.md) is a separate argument. See [scope and checks](audit.md) and [development notes](log.md).

## Local controls

Use Python 3.9 or later from this directory with assertions enabled. No installation or network access is needed.

~~~sh
python3 -I -B geometry.py
python3 -I -B certificate.py
python3 -I -B walk.py
python3 -I -B charge.py
~~~

* The geometry check enumerates nested offsets, distinguishes independent and locked face choices, and checks the ordered list of remaining links and plaquettes for four boxes.
* The certificate check uses rational arithmetic for the enlargement constants, two height errors, induction margins and sample finite spectra. It does not evaluate the Yang–Mills partition ratios.
* The walk check compares the network solves with sine and cosine sums, checks signed currents, and divides the two slope coordinates at rational breakpoints to test the ray path and oriented surface boundary identity. Network solves use floating point. Surface incidences use exact arithmetic.
* The charge check tests the SU(3) quadratic Casimir, the noncommuting score Hessian by centered differences, center weights, and a spectral cutoff example.

See [recorded output](check_output.txt) and [selected test records](trace.jsonl). Floating-point last digits may depend on the platform. The full directory except the manifest itself is covered by SHA256SUMS. The software only exercises examples and constants.

Text and data are offered under CC BY 4.0 and code under Apache-2.0. External works remain under their own terms.
