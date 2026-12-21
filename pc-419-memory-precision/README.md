# PC-419 · Finite-window current precision with retained memory

This is a partial result for the measurement protocols and reservoir limits defined in the manuscript. It does not assert a general bound for every open-system memory law.

Read the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-419), [proof](proof.md) and [scope and internal checks](review.md).

## Reproduction

Run `python3 -I -B check.py` in this directory using standard Python. Compare with [checks.txt](checks.txt). The finite tests include path enumeration, a thermal contact example, mesh convergence, the telegraph covariance integral and a rational two-level example. Neither the limit nor a general inequality follows from sampling.

For the separate [restricted example](submission/certificate.json) use Python 3.12 and the corresponding [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000419). From here run `python3 -I -B "$TASK/tests/verifier/check.py" "$PWD/submission"`, where TASK is the extracted task directory. See the [verdict](check_output.txt). The photon-counter input is the existing control of [#226](https://github.com/OpenRSI-Foundation/physics-commons/issues/226). The same lower endpoint 1.7777391287664823 is reproduced. The record flag compares with a built-in benchmark baseline. This local verdict does not verify the new proof, assign a Commons grade or imply expert approval.

## Record

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS). Verify the nine other files using `shasum -a 256 -c SHA256SUMS`.

The dated record includes selected research notes, source receipts, tests and manuscript snapshots from this investigation. It is incomplete. Earlier sessions, some searches, experimental steps, edits and unselected events are absent. Removed local paths are marked at the point of redaction. Earlier drafts can contain superseded statements. Use [proof.md](proof.md) for the final version.
