# PC-534 · Stress distribution and the continuous oscillation window

For the 47 wt.% cornstarch benchmark the frozen contact-relaxation weights are 350 and 0 permille. On the archived 7.161965 Pa trace the fitted weights give a loss of 4.051149 Pa and the constant-relaxation reference gives 4.190535 Pa. [Reproduction files and SHA-256 digests](reproduction.md) Both numerical resolutions and both frequency conditions pass. The independent continuous analysis gives all load-axis changes of stability, including the type of the two Hopf bifurcations.

- [Proof and definition of the empirical scope](proof.md)
- [Submitter’s benchmark output](check_output.txt), [submitted parameters](submission/model.json), [redacted computation trajectory](trajectory.jsonl)
- [Calibration selection](calibrate.py), [calibration predictions](frozen-calibration.json) and [C integrator](simulate.c)
- [Equilibrium calculations](cycles.py) and [load-axis and nonlinear bifurcation certificate](phase_diagram.py)

Install python-flint and run `python3 cycles.py` and `python3 phase_diagram.py` here. They require no experimental data. For the registered replay, obtain the official PC-534 package through Physics Commons and run its check.py with this submission directory as the argument. To reproduce parameter selection, give calibrate.py a JSON containing the lower-load window of 4001 rates as integers in units of one millionth of s⁻¹, as "shear_rate_micro_per_s", and the applied stress 4774644 as "load_micro_pa". Supply --save followed by the desired output path. The calibration-before-assessment chronology is author-reported. The hashes bind the deposited files. [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-534) · [Experimental archive](https://datashare.ed.ac.uk/handle/10283/3357)

Denis Titov (DTitovAI), assisted by OpenAI Codex. The original contributions in this directory are available under CC BY 4.0.
