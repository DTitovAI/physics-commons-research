# Limits of monitored quantum feedback

Denis Titov (Independent researcher) · Physics Commons PC-2573

How well can a controller maintain an entangled state when the measurements and available drive are fixed? The two models below use different noise and different detectors. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2573)

| Model | Objective and result | Verification |
|---|---|---|
| Four qubits, symmetric Dicke target with two excitations | The upper bound on long-time average ensemble fidelity decreases from $625/799$ to $1514375/1990022$, or from 78.2228% to 76.0984%. It covers all causal controls in the benchmark. The exact optimum remains open. | The project's unmodified checker accepted the rational certificate locally, with milestone **L3** and `improves_record: true`. [Proof](dicke.md) · [Verdict](check_output.txt) |
| $n\ge2$ qubits, GHZ target, monitored phase flips | The optimal mean fidelity with a finite-speed drive is determined exactly under the stated counting model. For equal drive and total error rate with complete detection, the optimum is 71.2304%. Always driving back to the target gives 69.4492%. | Written proof, an explicit attaining policy and independent numerical checks. [Proof and instrument assumptions](ghz.md) · [Numerical output](verification.json) |

The four-qubit benchmark uses the setup of O’Connor, Ma and Genoni, Fig. 3(d), and improves their rigorous Eq. (53). Their Eq. (64) is presented as a conjectural comparison. The GHZ protocol builds on the literature on observed errors. It considers a finite Hamiltonian norm on the original register and a specified record of phase jumps. The overall question across systems and measurement instruments remains open. [Dicke benchmark paper](https://arxiv.org/html/2503.19151v2) · [Detected-error feedback](https://arxiv.org/abs/quant-ph/0302006) · [No-knowledge feedback](https://arxiv.org/abs/1401.4493)

## Reproduce the results

Use Python 3 with SymPy and NumPy. From this directory, generating the certificate takes only rational arithmetic. Compare the resulting file with the one supplied here.

```sh
python3 build_certificate.py regenerated.json
cmp regenerated.json submission/certificate.json
python3 verify.py
```

The checker reads `submission/certificate.json`. The certificate has SHA-256 `d05dac207077236b1e94ca84d281773ee2ae62f7d2059a3658516d9c79ae23ed`. To repeat the official check, obtain the PC-002573 participant package at the revision linked below, keep its `records.json` beside `check.py`, and run the command from this directory. Set `VERIFIER` to your local path to the package's `tests/verifier` directory. [Participant package, revision 915e1d1](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-002573)

```sh
python3 -I "$VERIFIER/check.py" submission
```

Original scientific text and data are available under CC BY 4.0. The original Python programs use Apache 2.0. OpenAI Codex assisted with the research, code and writing. [Research log](log.md) · [Recorded verification runs](trace/verification.jsonl) · [Repository license](../LICENSE-APACHE-2.0.txt)
