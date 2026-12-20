# All fixed-particle Coulomb constants by finite occupation problems

[Problem PC-1610](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610) · [Written answer](proof.md) · [Comparison and checks](review.md)

The two-sided formula in Section 1 determines the unrestricted spatial supremum for each fixed particle number. Its explicit error tends to zero. The size of the algebraic problems makes high numerical accuracy impractical.

## Reproduction

Run **python3 -B check.py** with Python 3.9 or later from this directory, with assertions enabled. Only the standard library is used. Compare with [checks.txt](checks.txt). These are finite tests of parts of the proof.

## Earlier checker control

The official program for tasks/PC-001610 in OpenPhysics-Bench/physics-commons-tasks checks a two-electron trial. With authorized access, run the unmodified tests/verifier/check.py with the absolute path of the submission directory as its argument. The unchanged [input](submission/shells.json) is from [issue 201](https://github.com/OpenRSI-Foundation/physics-commons/issues/201). The [stored output](check_output.txt) reproduces 1.70136270526712. Its milestone and record fields refer to the benchmark configured in that program. They give no new score, project grade or verification of this theorem. No restricted benchmark files are redistributed.

[Log](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)
