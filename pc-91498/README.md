# PC-91498 · One pulse pair is optimal at weak coupling for arbitrary interior fractional prices

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91498 · Can one repeated pulse pair optimize conditional qubit coherence under asymmetric telegraph noise?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91498) · [Proposal #14434](https://github.com/OpenRSI-Foundation/physics-commons/issues/14434) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/telegraph-pulse-pairs/blob/f6dc13157d28ef6eeb7eca372c6a7f74032a4af3/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Put $\kappa=(1-\eta^2)v^2/2$. On any compact subset of $(0,1)^2$ for $((1-p)/\kappa,(1-q)/\kappa)$, for all sufficiently small $v>0$ uniformly in $0<\eta<1$, a unique pair is optimal. Its repetition beats every other word by at least a constant times $\kappa$ times the sum of $\min(|\Delta|^2,|\Delta|)$ over all dwell deviations. No minimum dwell or bound on the word length is needed. At $\eta=0.9$ and scaled prices $(0.3,0.1)$ no two fixed Hermitian norms with separately optimized dwell bounds can give the sharp value in this regime.

## Relation to prior work

Zhang and Cui prove the comparison at symmetric switching, near equal prices and around certified asymmetric examples. I use their priced spectral objective. A projective flow and a uniform comparison of losses from the optimal pair allow any fixed interior fractional price separation as the coupling tends to zero.

The coupling threshold is existential. General coupling and nonuniform limits at the edges of the price square remain open here. Please check the telescoping argument in §4, the price adjustment in §5 and the necessary trace inequality in §6. The obstruction concerns a proof technique.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The program checks the strict separation in Theorem 2 by rational inequalities. It also compares 1,800 floating point matrix products with the scalar limit. The latter comparisons are diagnostics. The uniform theorem uses the proof in §§2–5. The catalogue lists expert review and provides no automatic checker.
