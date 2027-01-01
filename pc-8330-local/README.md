# PC-8330 · Early local commutators and spectral correlations

Proposed full solution in the finite diagnostic sense of §1.

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8330) · [Work log](log.md)

The main test (§§2–5) uses noisy observations to recover hidden energy differences by signed triangle relations. In six levels it completes 13 observed differences to all 15. A companion example with 12 observable differences is ambiguous even with an entire noise-free curve. The broader decision criterion (§7) also handles arbitrary fixed probes. All results concern specified spectral statistics in finite sectors.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script uses two synthetic inputs, integer certificates, explicit nonidentifiability examples and 1,695 small deletion patterns. Read §8 for the precision assumptions. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
