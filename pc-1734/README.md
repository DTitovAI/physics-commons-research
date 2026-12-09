# Measuring stabilizer syndromes with a noisy interface

[Physics Commons PC-1734](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1734) · Partial result · Denis Titov, independent researcher

For one bipartition of a stabilizer memory, the optimal worst-case error of the complete measurement instrument equals one minus the best deterministic singlet fraction obtainable from the shared link state. [The proof](proof.md) gives exact finite-size curves for heralded loss, phase noise on repetition and Hamming blocks, and their stated conditional cases. It includes the returned data and syndrome label. Both modules have ideal internal operations; no claim is made about repeated noisy memory cycles or the full architectural threshold.

With Python 3.10+ and NumPy, run from this directory:

    python3 -I verify.py
    python3 -I matrix_check.py

[Verification output](verification.txt) · [Research record](log.md) · [Computational replay](trace/replay.json)

The main comparison is [Chu's intrinsic cut theorem](https://arxiv.org/abs/2609.39705). Further primary sources and credit are in the proof. The catalogue specifies review by an expert. OpenAI Codex (GPT-6) assisted with derivation, literature comparison, computations and writing.
