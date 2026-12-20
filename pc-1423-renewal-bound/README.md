# PC-1423 · Approximate return

At fixed positive gain the optimal trace error scales as success probability divided by the number of catalyst qubits. This includes the unconditional marginal, even with correlations. The proof compresses failed trials by a change of comparison input. It builds on [issue 378](https://github.com/OpenRSI-Foundation/physics-commons/issues/378).

The [auxiliary file](Renewal.lean) can be checked with Lean 4.35.0 in a matching Mathlib environment using `lake env lean Renewal.lean`. This checks additive finite-block identities only. For the official comparison run the PC-001423 verifier from OpenPhysics-Bench/physics-commons-tasks with `python3 -I -B /path/to/check.py submission` from this folder. It checks the registered exact theorem. Its [actual output](check_output.txt) reports a missing Solution.lean. This contribution is a written quantitative result outside that checker's formal target.

The [proof](proof.md) contains the argument and the [review](review.md) lists related sources, limitations and adversarial checks. Run the standard-library diagnostics from this folder with assertions enabled.

```sh
python3 -I -B check.py
shasum -a 256 -c SHA256SUMS
```

Compare stdout with [check.txt](check.txt). These diagnostics are finite tests. The mathematical claims require independent review. See [work log](log.md) and [selected UTC technical events](trace.jsonl).
