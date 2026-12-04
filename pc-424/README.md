# The crossover pressure and Borel-summable expansion of Ohmic quantum friction

For two identical Ohmic half-spaces at zero temperature, the normalized full multiple-reflection pressure at $\eta=v/(d\nu)=1$ lies between **0.053378428511122594750 and 0.053378428511122594751**. At 100 nm and 1 m/s this corresponds to approximately **1.386123682879 nPa**. This is a calculation for the quasistatic material law specified in PC-424. Experimental detection remains open. [Enclosure](enclosure.json) · [Derivation and certified error estimates](proof.md)

For all $\eta$, the pressure divided by its small-speed cubic law is a positive mixture of $(1+\eta^2\Lambda)^{-2}$. This gives strict complete monotonicity in $\eta^2$, alternating finite-order bounds and the first correction in terms of $\zeta(5),\zeta(6),\zeta(7)$. The resulting divergent small-speed series is Borel summable to the physical integral. The proof gives the exact large-order equivalent and the leading boundary divergence of the Borel transform at $s=\pm i$. [Proof](proof.md) · [Independent moment calculations](moments.py)

The registered grid checker gives A/L3 with enclosure **[0.0500306961335875, 0.05712958666294107]**, width at most **0.0070988905293535715**, compared with the frozen width 1. An independent integration analytically removes the angular variable and gives the narrower interval above. [Official local verdict](check_output.txt) · [Grid](submission/grid.json)

## Reproduction

Run in this directory with Python 3.12, NumPy 2, SciPy and python-flint 0.9.0.

~~~sh
python grid.py submission/grid.json
python -I /path/to/original/tests/verifier/check.py submission
python certify_pressure.py --order 46 --cutoff 80 --save enclosure.json
python certify_pressure.py --order 54 --cutoff 96
python moments.py
~~~

Use the original verifier with its original records file. [Verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000424/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, calculations, literature search and writing.
