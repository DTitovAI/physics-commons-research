# Ambient axial symmetry on the full regular rotating Nariai branch

The argument extends Zhou's four-dimensional smooth vacuum classification from $a^2/r_0^2\le1/8$ to the full regular cosmological double-root branch $0\le a^2/r_0^2<2\sqrt3-3$. It gives an explicit positive lower bound for an operator conjugate to each transverse Einstein operator. The argument uses the prescribed intrinsic rotating Nariai data, positive cosmological constant, compact marked sphere and normalized degenerate horizon generator in Zhou's theorem. [Proof](proof.md) · [Zhou's original result](https://arxiv.org/html/2611.11495v1#S6) · [PC-5094](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5094)

The separate benchmark certificate covers $0\le z\le179027994/2^{30}=0.16673281230032444\ldots$ using the original sufficient criterion. The unmodified checker returned A/L3 on a $140\times117$ partition. The new argument is needed to reach $2\sqrt3-3=0.4641016151\ldots$ and is submitted for mathematical review. [Certificate](submission/certificate.json) · [Checker output](check_output.txt) · [Work log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

## Reproduction

Python 3.12.14, SymPy 1.14.0 and NumPy 2.3.5 were used. From this directory run the following commands.

~~~sh
python -I verify.py
python -I check_pairing.py
~~~

The first script checks the geometry and tensor identities symbolically. The second integrates the original weak form and the completed form for 24 nonaxisymmetric smooth test tensors at two quadrature orders. It includes the near-endpoint case $z=0.46410$. The analytic inequalities supply the proof between sample points.

For an official replay, download the pinned files with an account authorized for the benchmark dataset and run the checker on the public input. The submitted file's SHA-256 is db32def60828ecbd73d9c1b7c2686f3f308f373b801399b81f2ee937f1ce78ae. [Benchmark and access](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) · [Pinned task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-005094)

~~~sh
hf download OpenPhysics-Bench/physics-commons-tasks --repo-type dataset --revision c8eaa2a1b604f4106a012d66f660644cbb6a8568 --local-dir benchmark tasks/PC-005094/tests/verifier/check.py tasks/PC-005094/tests/verifier/records.json
python -I benchmark/tasks/PC-005094/tests/verifier/check.py submission
~~~

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature searches, calculations and writing. Repository licenses apply to the original text and code.
