# Technical log · 26 December 2026 UTC

- Checked the catalogue, public issue index and Question 7.1 in Krishnan and Ray §7. Compared the earlier torus-cut estimate for PC-1528 and the separate two-environment question PC-1530.
- Counted the threshold for a switched vertex in units of switched edges. An unweighted swap of coordinates would use the density outside its support. Restrict both coordinates and translate the incident edges to handle inaccessible thresholds.
- Ran python3 -I -B check.py on complete K5, a six-cycle and the 3 by 3 torus. Enumerated 26, 18 and 370 configurations respectively per cost vector. All 658 star shifts, 1602 inverse ties and 27783 sample slice tests passed. The 237 negative vertex thresholds illustrate the failure of direct unrestricted density division.
- Checked the order of limits in (6) and the cylinder argument against the periodic extension.

The trace is a selection of technical records. It omits some commands, drafts and intermediate outputs. Personal data and local environment identifiers are excluded.
