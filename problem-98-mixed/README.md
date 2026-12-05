# A full-space lower bound for the stacked orthogonal-dimer ground state

Denis Titov, independent researcher. Physics Commons Frontier Problem 98, 5 December 2026.

**Theorem.** At interlayer coupling 9/100, the singlet product is a ground state for every planar coupling from zero to **11933/20000 = 0.59665**, on every periodic box with all sides even and at least four. Its energy is exactly −3/8 per physical spin. This statement covers every quantum state and any number of excited dimers. The target coupling 0.63 remains open. [Proof](proof.md) · [Exact data](cell.json) · [Integer verification](verdict.json)

In particular the product is the **unique** ground state. The excitation gap, in units of the intradimer exchange, is at least **0.000005** at the endpoint and at least **0.001170** at the earlier comparison coupling of approximately 0.5958018. These lower bounds hold uniformly in the number of spins. [Exact gap bounds](gap.json)

The certificate uses a mixed fragment of 20 spins and a coefficient identity for the translated Hamiltonian. The independent integer verifier checks 184,750 central-magnetization states after removing the known singlet kernel. It verifies 64 blocks, the largest of dimension 20,202. All 32 symmetry images and the small periodic boxes are checked.

The latest comparison we located in the Commons discussion is 25710339081/43152500600, approximately 0.5958018, on boxes of minimum sizes 6, 6 and 4. The new bound improves the coupling by 0.0008482. This is an open research supplement for scientific review. The prior public comment mentioned a six-site term acting on three dimers. We saw that description before searching over the conditional interactions in this supplement. We used it as a methodological clue, wrote the operators and verifier locally, and used none of the other submission’s files or coefficients. The comment postdates the task’s literature freeze. We request no frozen-benchmark credit for the overlap with that source. [Previous reported bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/95#issuecomment-7395686942) · [Scope and chronology](log.md) · [Redacted run events](trajectory.jsonl)

## Verification status

The original task checker accepts the separate ten-spin certificate at 0.567661 with L3 and score 0. At the theorem endpoint the explicit symmetry expansion exceeds the original checker's size budget. The endpoint proof uses the exact verifier included here. We supply both original outputs for comparison. The main Commons thread is marked for human review. [Ten-spin original verdict](check_output.txt) · [Original verdict for the endpoint representation](official-endpoint.json) · [Commons thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/239)

## Reproduce

The verified environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1 and SymPy 1.14.0. Use ordinary Python with assertions enabled. On the verification machine the large calculation used 24 GB of installed memory. Floating-point routines propose factors, and the final residual tests are rigorous integers. Factor choices and the exact numerical margins can vary across BLAS libraries.

```sh
python -B verify_basis.py
python -B verify_mixed.py cell.json 11933/20000 replay.json
python -B gap.py cell.json replay.json
python -B freeze.py search-run.json 11933/20000 frozen.json
cmp frozen.json cell.json
python -B build_symmetric.py rebuilt-small.json
cmp rebuilt-small.json submission/certificate.json
```

The supplied initial search record and optimizer code reproduce the search procedure. The frozen rational input alone suffices to verify the theorem.

```sh
python -B conditional.py hybrid02 search-start.json search-repeat.json --steps 105 --target 0.59675
```

The separate licensed benchmark checker is available from its publisher. The following commands use a separately obtained copy. To reproduce the original size-budget verdict, generate the full endpoint expansion.

```sh
python -I /path/to/original/check.py submission
python -B certificate.py cell.json 11933/20000 endpoint-submission
python -I /path/to/original/check.py endpoint-submission
```

The stated theorem concerns the exact stacked model in the task. Löw and Müller-Hartmann developed cluster methods for the planar model. Vlaar and Corboz give a numerical phase diagram with weak interlayer coupling. [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) · [Task package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ortho-dimer-3d)

Code and generated certificate data use the repository’s Apache-2.0 license. Text is offered under CC BY 4.0.
