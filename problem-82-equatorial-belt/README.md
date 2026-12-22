# A one-party equatorial belt for lossy two-qubit Bell tests

At 33/50 symmetric efficiency, constrain one party to the Schmidt belt of absolute axial component at most 1/3 and give the other party any eight axes. The full table is local for every pure two-qubit state. At 2/3 efficiency a belt of 1/5 suffices without a setting-count bound on either party. A separate estimate covers unrestricted eight-by-eight menus at 33/50 when the larger squared Schmidt coefficient is at most 7/12.

[Proof](proof.md) · [Source comparison and scope](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)

Run with Python 3.9 or later in this directory.

    python3 -I -B check.py
    python3 -B stress.py

The [exact interval bounds](checked.txt) supplement the analytic proof. The [tabulation and integral tests](stress.txt) are diagnostics.

The [official program](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-eberhard-qubit) checks a single proposed Bell functional and state. It does not verify a locality theorem. The [calibration input](submission/witness.json) and [verdict](check_output.txt) reproduce a near-threshold Clauser–Horne test, L2 with score 0. In the authorized package run python3 -I check.py /absolute/path/to/submission from its task directory. This control is not offered as a violation at 33/50.
