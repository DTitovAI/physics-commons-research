# Work log for Problem 11

6 December 2026, independent Physics Commons research by Denis Titov with OpenAI Codex (GPT-6). The linked [activity record](trajectory.jsonl) is a redacted reconstruction from files and observed actions. It contains no private conversation, credentials or internal model traces.

1. Consulted the public problem listing, searched for duplicate issues and obtained the published task instructions and checker. This workflow uses the public project site and is outside blind agent evaluation. No published T-state witness files, search code or benchmark runs were used for the construction.
2. Screened odd cyclic codes and their phases. A small-case rank calculation suggested a missing span at larger sizes. Replaced the finite observation by the all-length reversal argument.
3. Used exact parity coordinates to solve the seven-site question. Derived the Boolean phase obstruction and evaluated the permutation projection on five target lengths.
4. The literature search also surfaced a December 2026 unrestricted lower-bound preprint ([arXiv:2612.02236](https://arxiv.org/abs/2612.02236)). It postdates the benchmark cutoff and supplies no input to the proof or control. The separate face-state search was excluded from submission.
5. Built the seven-site support from the enumerated rays and verified it with the published checker.

## Local reproduction

Python 3.12.14, NumPy 2.3.5 and SymPy 1.14.0.

```sh
python3 verify.py --write
python3 verify.py
python3 /path/to/check.py submission
```

The script enumerates all 66 shift-fixed rays at seven sites and checks the two parity matrices. It examines 412 distinct parameter intersections, reconstructs the minimizing support, checks the unit construction at sizes 8 through 1000 and calculates the finite overlap bounds by exact cycle averaging. The official checker solves for the coefficients on the seven-site support. The result is valid A/L0, with no unrestricted record claim.

[References and assumptions](README.md) · [Proof](proof.md) · [Output](examples.txt) · [Checker output](check_output.txt)
