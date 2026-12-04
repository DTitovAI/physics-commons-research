# The crossover pressure and Borel-summable expansion of Ohmic quantum friction

For two identical Ohmic half-spaces at zero temperature, the normalized full multiple-reflection pressure at $\eta=v/(d\nu)=1$ lies between **0.053378428511122594750 and 0.053378428511122594751**. At 100 nm and 1 m/s this corresponds to approximately **1.386123682879 nPa**. This is a calculation for the quasistatic material law specified in PC-424. Experimental detection remains open. [Enclosure](enclosure.json) · [Derivation and certified error estimates](proof.md)

For all $\eta$, the pressure divided by its small-speed cubic law is a positive mixture of $(1+\eta^2\Lambda)^{-2}$. This gives strict complete monotonicity in $\eta^2$, alternating finite-order bounds and the first correction in terms of $\zeta(5),\zeta(6),\zeta(7)$. The resulting divergent small-speed series is Borel summable to the physical integral. The proof gives the exact large-order equivalent and the leading boundary divergence of the Borel transform at $s=\pm i$. [Proof](proof.md) · [Independent moment calculations](moments.py)

The submission to PC-424 claims partial progress for the zero-temperature, nonretarded Ohmic model. The public calculations below give the narrow interval and the velocity expansion. The author withdrew the claim of improving a published record. [Review thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/215)

## Reproduction

Run in this directory with Python 3.12, NumPy, SciPy and python-flint 0.9.0. Both quadrature orders reproduce the displayed endpoints. The last command compares the first five exact moment coefficients with independent numerical integrals.

~~~sh
python certify_pressure.py --order 46 --cutoff 80
python certify_pressure.py --order 54 --cutoff 96
python moments.py
~~~

## Optional replay of the benchmark grid

At benchmark revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`, the frozen `tests/verifier/records.json` compares the normalized interval **width** with 1, to be minimized. Its stated reference is the Barton low-speed coefficient and its corrigendum. The versioned verifier returned a width of 0.0070988905293535715 and the interval [0.0500306961335875, 0.05712958666294107] on the submitted grid in the author's local replay. The acceptance flag in the saved JSON is specific to that benchmark comparison. [Frozen records](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000424/tests/verifier/records.json) · [Grid](submission/grid.json) · [Local output](check_output.txt)

The dataset owner manages access. Reviewers can request access on the dataset page and use the Hugging Face CLI signed in to their authorized account. From this public `pc-424` directory, the following commands fetch the original statements, verifier and frozen records at the same revision and run the verifier on the submitted grid. [Dataset access](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) · [CLI documentation](https://huggingface.co/docs/huggingface_hub/guides/cli)

~~~sh
hf download OpenPhysics-Bench/physics-commons-tasks --repo-type dataset \
  --revision c8eaa2a1b604f4106a012d66f660644cbb6a8568 --local-dir benchmark \
  tasks/PC-000424/environment/task/task.md tasks/PC-000424/tests/verifier/statement.md \
  tasks/PC-000424/tests/verifier/check.py tasks/PC-000424/tests/verifier/records.json
python -I benchmark/tasks/PC-000424/tests/verifier/check.py submission
~~~

The SHA-256 of `submission/grid.json` is `70f7468e0ff436e2b091f7ae6778ae8c9d5dae427dba1469a8d54c7af2a653c7`. The author matched the local task, checker and records against the Git blob IDs at that revision. [Pinned package manifest](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000424?recursive=true) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, calculations, literature search and writing.
