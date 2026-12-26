# Technical work log · YM-E5 · 2026-12-26 UTC

The times in the selected events are UTC. The paragraphs describe the research steps in order.

1. Compared the continuum problem with the threshold test in #6396 and the signed-weight failure in #9980. Checked leading related submissions and proof versions. A search for short-time spectral reconstruction, optimal Fourier recovery and support of signed moments pointed to polynomial filtering and Stieltjes inversion. The signed, resolution-dependent transform needs a separate argument.
2. Calculated the effect of the first omitted even harmonic for orders 1, 2, 4, 8, 12 and 32. The signed reading was zero throughout. At order 12 the selected value was 1/677 and the squared residual was 1/916658. Tested an independent pair of phases. That choice can give a negative purported squared residual, so the construction uses the same phase.
3. Local mass and positivity of the original spectral modes allow a lower estimate on the residual on a shrinking set. A counterexample changing with the resolution was inadequate for sharpness. Replaced it by recursive corrections at decreasing fixed levels on one probability family. Tested ten stages in logarithmic coordinates with target 7/16 and unit time and trial scales.
4. For all square orders rewrote the moving exponential as ordinary moments plus a triangular transform. Checked the inverse on terminal intervals and by iterated kernels. Independently expanded the analytic factor through order 11. Checked cancellation at the first resolution and recovery of the growth rate at larger orders.
5. Tested a second zero-energy direction. A time difference erases it. Used undifferenced vectors for the full-space implication and proved the marker-product procedure under a condition on the marker alone. In the transfer example both insertions return the vacuum line and the paired bound is exact at finite separation.
6. Ran `python3 -I -B pc-141/check.py` in the working layout and `python3 -I -B check.py` in the package. The supplied output reproduces the finite checks. Compared open and closed submission bodies, the published catalog and the pending list. No official automatic checker applies to this expert question.

The JSONL is a selected technical record. It contains retrieval metadata, comparison counts, technical notes, file snapshots and reproduction commands with output. Some searches, intermediate edits, commands and exploratory outputs are absent. Personal details and local environment identifiers are omitted. The work has internal checks only.

