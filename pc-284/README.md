# PC-284 · Bell nonlocality with public measurement settings

The registered $I_{3322}$ reference is $1/10$. Our attainable value is $1/3$. It is also the exact maximum over all behaviors with one nonsignaling product-at-the-matched-pair decomposition per public setting pair. The witness satisfies every two-setting CHSH inequality. It is a postquantum distribution, as permitted in the problem statement. The more general secret-key question allows protocols outside this certificate. [Proof](proof.md) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-284)

The attaining example uses a choice from four stated deterministic strategies and two components at each of the nine pairs. An outer linear program with four rectangles per pair supplies a matching dual. Its rational multipliers and proof of weak duality are independently checkable. [Witness](submission/witness.json) · [Rational dual](dual.json) · [Exact arithmetic output](verification.json)

## Reproduction

Run the following from this directory with Python 3.9 or later. The first command uses only the standard library. For the second, set VERIFIER to the tests/verifier directory of the participant package, with its own records.json beside check.py. [Participant package at the tested revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-000284)

~~~sh
python3 -I verify.py
python3 -I "$VERIFIER/check.py" submission
~~~

The local run of the project checker verifies the extension and reports L3. The upper bound has a separate exact arithmetic check. [Full checker output](check_output.txt) · [Research log](log.md) · [Command outputs](trace/verification.jsonl)

Text and original data are licensed under CC BY 4.0. The original Python verifier is licensed under Apache 2.0. OpenAI Codex assisted with the mathematics, source comparison, code and writing. [Repository software license](../LICENSE-APACHE-2.0.txt)
