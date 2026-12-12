# One-basis rigidity for symmetric hidden-ray models with a common radial law

Denis Titov · Independent researcher · 12 December 2026 · [PC-392](https://openrsi.foundation/openrsi-physics/#commons/p/PC-392)

The [proof](proof.md) establishes a partial result. In complex dimension $d\ge3$, the Born probabilities for one fixed orthonormal basis, for almost every input ray, force a preparation-independent angular displacement law to be concentrated at zero. This includes singular laws and allows the response probabilities to depend on the measurement context. The original problem permits a different displacement law at each ray.

The argument uses positivity near the coordinate hyperplanes, local spherical means with a continuous spectral parameter and normalization on a simplex. The continuation in the spectral parameter handles averaging operators with zero eigenvalues. Section 5 treats exceptional inputs and stability. [Aaronson, Bouland, Chua and Lowther](https://arxiv.org/abs/1303.2834) give the symmetry definitions and the open question. Our [earlier work on sequential measurements](https://github.com/OpenRSI-Foundation/physics-commons/issues/435) used a larger hidden-state space.


## Verification

Use Python 3.9 or later with its standard library, with assertions enabled. Run these commands in this directory.

~~~sh
python3 -I -B verify.py
python3 -I -B trace/replay.py
~~~

The first command repeats the mathematical checks. Compare its output with [verification.txt](verification.txt). The second reconstructs the proof and test program from their recorded edits and compares them and the recorded output byte for byte with this package. It never executes text from the record.

The [Codex tool record](trace/trajectory.jsonl) is a task-specific export of selected events. It retains research URLs, original file edits and test results. Commands are relative to this directory. Unrelated work, private paths, session identifiers and personal conversation are excluded. The work log and submission metadata were prepared separately. The proof retains its original draft heading for reproducibility.

The [work log](log.md) details the checks of the differential equation and the direct moment calculation. These finite tests cannot verify the analytic, almost-everywhere and compactness arguments. We request mathematical review. No Lean proof of the unrestricted statement or official score is supplied.
