# PC-12187 · One pure tensor across all large torus sizes

Read the [proof](proof.md) and [scope and internal review](review.md). This is a partial result for expert evaluation. No checking program is specified on the problem card.

Run `python3 -B check.py` from this directory with Python 3.9 or newer, assertions enabled, standard library only. Compare to [check.txt](check.txt).

The script checks every site and positive edge in even tori of sides 4 through 36, enumerates counter cycles, checks flag counts including equal marks along one axis, counts phases of a non-square patch and verifies a weighted qubit residual example. It uses integer and rational arithmetic. It does not construct a ground-state PEPS for an arbitrary Hamiltonian.

[Technical log](log.md) · [Selected records](trace.jsonl) · [Checksums](SHA256SUMS)
