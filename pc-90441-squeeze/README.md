# PC-90441

The proposed affirmative solution is in [proof.md](proof.md). The hypotheses imported from the endpoint paper and the scope of the tests are listed in [review.md](review.md).

Run `python3 -B check.py` from this directory. Python 3.9 or newer, standard library only. Do not enable optimization. The saved [output](checks.txt) is from Python 3.12.14. All inequality decisions use integer operations and outward rounding. The printed floating-point conversions are for display.

For an additional check of the data transcription, take the trial.json linked in Section 1 of the proof. Divide c[2], c[4], ..., c[16] by c[0], compare with the eight rounded coefficients in Section 7 and check the V rows for (1,0) and (1,1). The file itself is not bundled. The endpoint proof is cited separately. Replaying the local checks does not verify that proof.

See [log.md](log.md), [the technical selection](trace.jsonl) and [file hashes](SHA256SUMS).
