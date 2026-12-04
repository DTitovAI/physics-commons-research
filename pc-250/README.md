# An analytic lower bound for ideal one-way BB84

One round of noisy repetition gives positive asymptotic key at every symmetric error probability strictly below $0.131151010707664\ldots$. The proof reduces Bob's and Eve's conditional entropies to a comparison of two guessing errors, including a finite even-block bound. At 13.115% the sufficient example uses $2^{39}$ sifted bits per inner block. This establishes positivity even where the attainable rate can be extremely small. The unrestricted optimum remains open. [Proof](proof.md) · [PC-250](https://openrsi.foundation/openrsi-physics/#commons/p/PC-250)

The unmodified official checker separately certifies positive rate at **13.005%** with a 2,000-bit block and trusted flip probability 0.3955. It returned A/L3 and a rate enclosure of $[7.83846492539,8.12974080851]\times10^{-17}$ secret bits per sifted bit at the displayed precision. The reference stored by this checker is 12.9379%. Physics Commons previously recorded 13.0% for a related quantum-capacity task. [Input](submission/protocol.json) · [Checker output](check_output.txt) · [Work log](log.md) · [Redacted tool trajectory](trajectory.jsonl) · [Related submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/55)

## Reproduction

The analytic checks used Python 3.12.14, python-flint 0.9.0 and NumPy 2.3.5. From this directory run the following command.

~~~sh
python -I verify.py
~~~

It isolates the cubic threshold, certifies the four finite-block examples by Arb interval arithmetic and compares the component bounds to direct matrix diagonalization and binomial sums on 27 small blocks. The proof specifies the worst-case security reduction used to infer an achievable rate. [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018) · [Kern and Renes](https://arxiv.org/abs/0712.1494)

For an official replay, use an account authorized for the dataset, NumPy and mpmath (1.3.0 in our replay). The submitted file's SHA-256 is cdb069eca61302cb949965bfc518e22b808be9f2bfa04b8b473b0188ee92319e. The source and frozen records were matched to the pinned revision before replay. [Dataset and access](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) · [Pinned task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000250)

~~~sh
hf download OpenPhysics-Bench/physics-commons-tasks --repo-type dataset --revision c8eaa2a1b604f4106a012d66f660644cbb6a8568 --local-dir benchmark tasks/PC-000250/tests/verifier/check.py tasks/PC-000250/tests/verifier/records.json
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python -I benchmark/tasks/PC-000250/tests/verifier/check.py submission
~~~

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature searches, calculations and writing. Repository licenses apply to the original text and code.
