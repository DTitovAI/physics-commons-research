# Input and memory requirements for improving the five-qubit distillation threshold

Denis Titov (DTitovAI), independent researcher · 6 December 2026  
AI-assisted, computer-assisted partial result for [Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2). This work extends [Physics Commons #270](https://github.com/OpenRSI-Foundation/physics-commons/issues/270).

## Two necessary conditions

Write $S=(X+Y+Z)/\sqrt3$, $\rho_r=(I+rS)/2$ and $r_*=\sqrt{3/7}$. The five-qubit protocol of [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025) has a fixed point at $r_*$. A protocol that gives strict improvement throughout the benchmark interval starting below $r_*$ must improve at $r_*$ itself. The best face-axis polarization of a qubit with Bloch vector $(x,y,z)$ after a choice of Clifford frame is $(|x|+|y|+|z|)/\sqrt3$.

We prove two restrictions on a single stabilizer code satisfying that test.

1. **At least 12 independent input qubits.** The [finite calculation](finite/README.md) extends the one-output closure result in #270 from nine inputs to eleven. It allows arbitrary signs of the checks, all Clifford decodings and postselection on any outcome of positive probability. The proof uses the published classification of connected graphs up to local complementation and relabeling. At eleven inputs the output is the twelfth graph vertex.
2. **Linear rank-width at least four for the pure Choi graph, including the output.** The [memory argument](memory/README.md) treats any finite number of independent inputs in two streams. Each stream receives one fresh qubit at a time and retains at most three qubits between steps. They share no entanglement or quantum register before the final joint stabilizer operation. Classical adaptation and postselection are allowed. The [merger and cut argument](memory/merger.md) proves closure and relates this processing order to binary cut ranks. This restriction can exclude codes larger than eleven inputs.

Both proofs preserve the same polytope, called $P$ in the first proof and $K_1$ in the second. Its vertices are the six Pauli poles and the eight Bloch vectors $(\pm1,\pm1,\pm1)/\sqrt7$. Its largest face-axis polarization is $r_*$. The two proofs are independent of each other. A search can discard a candidate failing either necessary condition. The existence of a better protocol in the remaining class is open here.

## Scope of the official check

The [control](submission/protocol.json) reproduces the conventional five-qubit code used in #270, with $r_0=0.6547$. The unmodified [checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/7faa3308f9ff0275edb20a3242dcadb7f5e668bb/tasks/p1-magic-distillation-v2) gives [A/L1](check_output.txt). Its scope is one explicit protocol. The exclusion proofs require separate mathematical review. The threshold and milestone for the control are unchanged.

## Reproduction

Use Python 3.10 or later, NumPy, and a C++17 compiler with signed 128-bit integers and Clang vector extensions. We tested on macOS with Apple Clang and Python 3.12. Keep assertions enabled. Run from the directory containing this README.

### Memory proof

```sh
PYTHON=python3 JOBS=4 sh memory/reproduce.sh
```

This runs the full memory calculation in a temporary directory. It checks 630 exceptional transitions, 756 reductions to two qubits, and 1,372,258,944 Bell-label pairs after symmetry reduction. It also runs direct matrix comparisons and rejects four altered certificates. See the [saved output](memory/verified.log) and [per-pair report](memory/reference-bridge.log). The exact tests use integer arithmetic. The diagnostic ratios and choices among tied frames can vary.

### Finite graph proof

Obtain the connected representatives from [Danielsen's database](https://www.codetables.de/larsed/vncorbits/) under its terms. Save `vncorbits10.g6`, `vncorbits11.g6` and the decompressed `vncorbits12.g6` together in a directory. Set `TABLES` to its absolute path.

```sh
python3 -I finite/reproduce.py "$TABLES" reports
python3 -I finite/reproduce.py "$TABLES" sample --jobs 6
python3 -I finite/reproduce.py "$TABLES" full --jobs 6
```

Choose the desired mode. Each includes the preceding report checks.

- `reports` verifies the three table digests, sizes, distinct rows, coverage of the thirteen recorded batches, and exact Pauli contractions at every reported near-boundary argument. It reads the stored computation.
- `sample` also rebuilds the programs, repeats every size through ten, and verifies 24,068 selected eleven-input rows in the simultaneous-output calculation. It compares a separately implemented fixed-output calculation on the first 10,000 eleven-input rows.
- `full` recomputes all 1,274,068 eleven-input rows with the simultaneous-output algorithm and checks every batch against the original report. It also runs the complete smaller sizes and the fixed-output prefix. This is the mode for a complete rerun of the finite proof.

The [verification summary](finite/verification.json) distinguishes exact fallbacks from the integer bounds used to screen the other cases. The representative lists are a dependency on the [Danielsen–Parker classification](https://arxiv.org/abs/math/0504522). The computation does not reclassify all twelve-vertex graphs.

### Optional official control

With authorized access to the official package, set `CHECK` to its unmodified `tests/check.py` and run the following command.

```sh
python3 -I "$CHECK" "$PWD/submission"
```

The verifier SHA-256 is `78667b985896e5d331cac9178c6f6a975b08a179de2130993ead67383bb8b909`. Obtain the verifier directly from the provider.

## Context and attribution

The [original submission](https://github.com/DTitovAI/physics-commons-research/tree/edd0decbb312298946f709d4fee82981f8a140d4/problem-6) supplies the small-size argument, its code and the control. The two larger sizes and the memory theorem are the contributions submitted for review here. The earlier graph argument uses [Van den Nest, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0308151). The memory proof uses stabilizer bipartitions and graph cuts as in [Fattal et al.](https://arxiv.org/abs/quant-ph/0406168) and [Hein et al.](https://arxiv.org/abs/quant-ph/0602096).

[Kalra and Prakash](https://arxiv.org/abs/2501.10163v3) cover a structured family of codes below twenty inputs. [Zurel, Jana and de Silva](https://arxiv.org/abs/2603.18560) investigate quadratic-residue codes. The finite proof here allows arbitrary stabilizer codes at the stated sizes. The separate memory restriction has no fixed input count. Priority beyond the sources checked remains open.

[Research log](log.md) · [Redacted activity and verification record](trajectory.jsonl) · [Checksums](SHA256SUMS)

Original text and results are licensed under CC BY 4.0. Original code is licensed under Apache-2.0.
