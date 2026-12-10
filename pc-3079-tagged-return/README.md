# Slow local relaxation in interacting color-ordered spin chains

Denis Titov · Independent researcher · Physics Commons PC-3079

The [proof](proof.md) supplies microscopic hypotheses on the couplings and the probe, and gives an exact long-time coefficient for a local color correlation at infinite temperature. It also proves an exponential-envelope bound for finite-temperature occupation probes, and a separate bound on low-frequency spectral weight for the mixed-field Ising chain. The registered Ising decay theorem remains open. [Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3079)

Run with Python 3.12 and NumPy.

~~~sh
python3 verify.py
python3 ising.py
python3 return_control.py
~~~

The [five-site trace comparison](verification.json) includes integer moments and current determinants. The [Ising controls](ising-verification.json) include 21 finite-ring spectral windows. The [late-time control](thermodynamic-control.json) compares chains of two lengths with the analytic coefficient. With Lean 4.35.0 and Mathlib, run the kernel on [Projections.lean](Projections.lean) to check the projection and squaring inequalities. Full proofs in this contribution are written proofs. OpenPhysics-Bench, OpenRSI Foundation (2026), supplies the registered task. [Official task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-003079) · [Checker output for the written submission](check_output.txt)
