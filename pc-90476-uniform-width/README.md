# A uniform width for Ramsey timing · PC-90476

The [proof](proof.md) establishes global grid optimality for every number of clocks and every admissible separation at pulse widths up to 1/25, including coincident starts. The unrestricted question is still open in this submission.

Run `python3 -B check.py` in this folder using Python 3 with assertions enabled. All arithmetic in the [certificate](check.py) uses integers and rational fractions. Compare with [checks.txt](checks.txt). This verifies the constants in §6. A second test compares the excursion decomposition to direct coverage on a mesh in eighths of a pulse and on reproducible sampled schedules. The mesh tests do not estimate the spectral sum. The variational estimates and the counting argument are mathematical steps requiring review.

See [scope](review.md), [log](log.md), [selected technical record](trace.jsonl) and [SHA-256 file list](SHA256SUMS).
