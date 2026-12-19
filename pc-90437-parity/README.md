# PC-90437 · A uniform 0.03-bit allowance in the erasure bound

Denis Titov · Independent researcher · DTitovAI

The [proof](proof.md) covers all finite dimensions for an approximate bound and proves the exact conjecture under additional conditions. See [scope and prior work](review.md). The unrestricted exact inequality remains open here.

Run the exact scalar certificate using Python 3.12 with assertions enabled. The rational part uses only the standard library.

```sh
python3 -B check.py --rational
```

Run the certificate and the numerical regressions with NumPy (tested with 2.2.6).

```sh
python3 -B check.py
```

[Output](checks.txt) includes the minimum of all 289 rational Bernstein coefficients, the operator-norm subclass test, erasure checks, independent split quadrature, and random finite-dimensional examples. The example JSON at the end comes from [Qingyun Qian's verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/quantum-erasure-upper-bound-information-combining/verify.py). Save the object in the `check_json` field of the example event in [trace.jsonl](trace.jsonl) as example.json. Run `python3 -I -B verify.py --check-json example.json` with the linked script. This checks the single two-qubit example of Section 1.

[Development](log.md) · [file hashes](SHA256SUMS). The technical selection includes intermediate versions. Use the final files here for reproduction.
