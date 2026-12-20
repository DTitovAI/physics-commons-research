# A local obstruction to extending horizon rotation with a conserved source

[Problem PC-5094](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5094) · [Written answer](proof.md) · [Comparison and checks](review.md)

The example has analytic metric and null energy. The stress tensor is constructed from the metric. The conclusion concerns that unrestricted source class only.

## Reproduction

Run **python3 -B check.py** with Python 3.9 or later from this directory, with assertions enabled. Only the standard library is used. Compare with [checks.txt](checks.txt). These are finite tests of parts of the proof.

## Earlier checker control

The official program for tasks/PC-005094 in OpenPhysics-Bench/physics-commons-tasks checks a vacuum coercivity test. With authorized access, run the unmodified tests/verifier/check.py with the absolute path of the submission directory as its argument. The unchanged [input](submission/certificate.json) is from [issue 227](https://github.com/OpenRSI-Foundation/physics-commons/issues/227). The [stored output](check_output.txt) reproduces 0.16673281230032444. Its milestone and record fields refer to the benchmark configured in that program. They give no new score, project grade or verification of this theorem. No restricted benchmark files are redistributed.

[Log](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)
