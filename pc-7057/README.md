# Finite-sample ontic decoding for two high-overlap quantum states

Denis Titov, Independent researcher. Written partial result for PC-7057.

For $n$ independently prepared binary-labeled copies, a decoder sees the complete joint ontic record and the index of a uniformly sampled copy. Under exact joint Born statistics and pairwise preparation uninformativeness, its worst-model optimal error has order $\min\{1,1/(n\sqrt{1-c^2})\}$, where $c>1/\sqrt2$ is the inner-product overlap and $c<1$. The upper bound is universal. An explicit model realizes the matching lower order for every admissible $n,c$. At overlap 0.90, 1,000 copies suffice for error at most 0.6%. The question about a specified copy on one containing whole has additional hypotheses. [Written proof](proof.md) · [Problem PC-7057](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7057).

Myrvold obtained a random-copy bound for smaller overlaps. H. Abdulsater later proved the high-overlap qualitative convergence milestone and exhibited a one-site obstruction. This follow-up determines the finite-sample rate, including the regime of increasingly similar state pairs. It uses the spectral state exclusion criterion and the binary product exclusion cost, with attribution and self-contained arguments in the proof. [Myrvold](https://arxiv.org/abs/1803.04023) · [Abdulsater and official checker verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/256) · [Johnston, Russo and Sikora](https://arxiv.org/html/2311.17047) · [Bandyopadhyay et al.](https://arxiv.org/abs/1306.4683).

## Reproduction

Run the finite checks with Python 3.10 or later and NumPy.

    python3 verify.py

The checks use exact rational probabilities for pairwise marginals, exclusion measurements, and erasure mixtures. They also compute physical matrices and their nuclear norms, test complex joint measurements across the erased block and its exterior, and compare the bounds for 1,666 rational parameter pairs. [Results](verification.json)

In a Lean 4.35.0 Mathlib project at revision 56a005855ea17e0b0958f73ec801ae140b0a1679, run the following with the path to this submission.

    lake env lean /path/to/submission/Solution.lean

Lean verifies the bound on the conditional number of errors from the spectral inequality, the pairwise moment identity, the weighted exponential moment inequality, and the residual response probabilities. The new minimax theorem and its connection to quantum exclusion are proved in writing. The registered comparator targets the previous qualitative statement. The local run of the unmodified wrapper returned a null score because the Linux judge environment was unavailable. [Lean lemmas](submission/Solution.lean) · [Local wrapper output](check_output.txt) · [Replay log](trace/verification.jsonl)
