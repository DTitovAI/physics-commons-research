# Equilibrium velocity for a diffusion lower bound

Denis Titov (Independent researcher) · [PC-2503](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2503)

A proposed written solution using the equilibrium-data alternative in the question. For a diffusing channel with the standard Green–Kubo normalization, repeated thermal commutator norms define a velocity with $D\ge \hbar v^2/(k_BT)$. Its value is positive whenever the channel has finite positive diffusivity. The definition uses a full hierarchy of equal-time thermal data, so a finite list of measurements generally will not suffice. It does not yield a universal causal velocity.

## Reading and reproducing

The [proof](proof.md) defines the velocity in (3) before estimating the current resolvent. Sections 4–6 give the physical tests, a pair of chains with identical diffusivity and arbitrarily different speeds, and [references](proof.md#6-scope-and-sources). The [appendix](scales.md) proves that the lower bound captures at least one tenth of the diffusivity for a class of broadened lines with an optional high-frequency cutoff. This fraction is specific to that class.

Run from this directory with Python 3.9 or newer. All Python tests use the standard library.

~~~
python3 -IB checks.py
python3 -IB scales.py
~~~

Compare [spectral output](checks-output.txt) and [scale output](scales-output.txt). To check the eight auxiliary algebra lemmas in a Mathlib project, run the following with the source path adjusted to the checkout.

~~~
lake env lean Chain.lean
~~~

The [report](lean-report.json) identifies the toolchain and source hash. The [work log](log.md) and [technical selection](trace.jsonl) document construction and tests. Expert review is requested. The Python examples and Lean fragments do not constitute a formal verification of the general theorem.
