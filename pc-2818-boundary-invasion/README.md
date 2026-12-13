# PC-2818 — A uniqueness theorem and an existence criterion for finite resonant chains

Denis Titov · Independent researcher

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2818) · [Main result and proof](proof.md) · [Steering and endpoint density](control.md)

**Partial result.** At all positive bath temperatures and damping, for every finite length of at least four, any two strictly positive starting states have equivalent transition laws at every positive time. An invariant probability on the positive sector, if it exists, is unique and attracts every point in total variation. Existence follows from uniform integrability of total action along a sequence of expected occupation measures. The remaining high-action estimate has not been proved.

The important boundary calculation is (5) in the main text. When an interior mode vanishes, keep its phase as an extra coordinate. Contraction of that phase measures the logarithmic growth of a small amplitude in the **action** variable. At the first zero next to an active block, a controlled pulse forces strictness. This works even when several interior actions vanish at once.

## Relation to prior work

* [Hani, Li, Nahmod and Staffilani, introduction and Theorem 1](https://arxiv.org/pdf/2505.16018) address three modes with a choice of thermostat and a sufficiently hot bath. Their proof treats both overheating and freezing. Here the angular noise coefficient depends only on the neighboring action, as in PC-2818. We do not use their three-mode drift bound for the longer chain.
* [Baxendale](https://link.springer.com/article/10.1007/BF00367301) relates relative entropy, invariance and Lyapunov exponents for stochastic flows. [Malicet](https://arxiv.org/abs/2006.15397) studies random circle products. The driving environment here is the active chain. The conditional calculation, disintegration at equal endpoints and control comparison are proved directly.
* [Benaïm](https://arxiv.org/abs/1806.08450) gives the general persistence perspective. [Kulik and Scheutzow](https://arxiv.org/abs/1407.8353) give the form of Doob's regularity theorem used for the final ergodic conclusion.

## Reproduction

Run the Python scripts from this directory in Python 3 with assertions enabled. Run Lean in a working Mathlib project with the versions in [lean-report.json](lean-report.json).

~~~
python3 -IB checks.py
python3 -IB diagnostics.py
lake env lean Pulse.lean
~~~

[Exact jet check](checks.py) and [output](checks-output.txt). [Circle-flow diagnostic](diagnostics.py) and [output](diagnostics-output.txt). [Five auxiliary algebra lemmas](Pulse.lean). These checks cover the local computations only. There is no formal proof of the stochastic theorem or official checker score here.

[Work log](log.md) · [Technical events](trace.jsonl). This is a normalized technical selection from interactive work with OpenAI Codex. It includes source observations, derivation summaries, file creation and changes, test commands and results. Event times are UTC recording times. Local identifiers are removed. Applying the recorded write, append and replace events in order reproduces the other files in this directory. Independent mathematical review is requested.

Original text and data are licensed under CC BY 4.0 and original code under Apache-2.0.
