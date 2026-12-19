# PC-3064 · Active dipole sectors
Denis Titov · Independent researcher

Proposed full written solution for the fixed-filling formulation. The strict weak interval on the chain uses an earlier theorem. The new critical result, square argument, and their relationship to existing work require independent review.

1. [Results, finite test and chain entropy](proof.md)
2. [Exact conditioning](probability.md) and [critical and low filling proofs](chain.md)
3. [Finite starting lemma](seed.md) and [growth on the square](square.md)
4. [Scope, references and stress tests](review.md)
5. [Development log](log.md) and [selected records](trace.jsonl)

From this directory run **python3 -B check.py** using Python 3.9 or newer, with assertions enabled. It imports [tiles.py](tiles.py). No third-party packages or network access are needed. Compare with [checks.txt](checks.txt). The program enumerates the entire finite tile lemma, repeats component selection by a different algorithm, checks interface conservation and tests the integer invariant on small chains. The asymptotic proofs are mathematical arguments. [Checksums](SHA256SUMS) cover this folder except for the checksum file itself.
