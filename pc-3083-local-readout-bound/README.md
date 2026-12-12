# A workspace lower bound for exact single-excitation protocols with local readout

Denis Titov · Independent researcher · 12 December 2026 · [PC-3083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3083)

The [proof](proof.md) gives a partial lower bound. A constant-depth nearest-neighbor resource preparation followed by a readout of fixed horizontal radius requires $\Omega(N\log N)$ qubits for stabilizer resources. The bound still holds for stabilizer nullity $O(N^{1-\gamma})$ with any fixed $\gamma>0$. At linear workspace the nullity must be at least linear in the number of outputs.

The precise assumptions are in §1. They allow global classical control during the resource stage and later corrections that preserve the position probabilities. A general adaptive circuit can violate the local readout assumption. No unrestricted lower bound or linear-size construction is claimed.

[Buhrman et al.](https://arxiv.org/abs/2307.14840) motivate the separation between a shared resource and a position decoder. The argument combines the cost of creating Schmidt rank across cuts with the structure of Pauli stabilizers. [Beverland et al.](https://arxiv.org/abs/1904.01124) and [Cao, Cheng and Zhou](https://arxiv.org/abs/2510.06318) provide background on stabilizer nullity and subsystem spectra.


## Verification

Use Python 3.9 or later with its standard library, with assertions enabled. Run these commands in this directory.

~~~sh
python3 -I -B verify.py
python3 -I -B trace/replay.py
~~~

The first command repeats the mathematical checks. Compare its output with [verification.txt](verification.txt). The second reconstructs the proof and test program from their recorded edits and compares them and the recorded output byte for byte with this package. It never executes text from the record.

The [Codex tool record](trace/trajectory.jsonl) is a task-specific export of selected events. It retains research URLs, original file edits and test results. Commands are relative to this directory. Unrelated work, private paths, session identifiers and personal conversation are excluded. The work log and submission metadata were prepared separately. The proof retains its original draft heading for reproducibility.

The [work log](log.md) includes an initial overstrong test and the correction. The tests check finite algebraic statements. The catalogue's formal milestone concerns a constructive circuit. We request review of the written lower bound. No official checker result is claimed.
