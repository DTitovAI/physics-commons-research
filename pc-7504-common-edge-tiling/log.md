# Technical log · PC-7504 · 26 December 2026 UTC

- 07:05–07:06. Consulted the card, the problem listing OP-00025, and the source paper arXiv:2209.01443. Searched for results on jumps, compact eigenfunctions and linear repetitivity.
- 07:10–07:11. Checked the tiling and graph definitions. Pairing paths with connectors trapped between the paths left no planar access to the exterior. Shifted to end hubs and rows above and below with staggered endpoints. Searched recent work and obtained arXiv:2612.38823.
- 07:12. Separated the end connector into a square and two pentagons. This keeps both exposed sides strictly longer than the unwanted overlaps. Chose the divisibility marker and computed positive densities for each scale.
- 07:14–07:15. Ran **python3 -I -B check.py** on nine scales. The common-side graph derived from the doubled coordinates produced the required odd blocks from 2 to 1022 columns. Chose a rank comparison with independent finite blocks to control the IDS at discontinuities.
- 07:16 onward. Wrote the geometric and spectral proof. Checked finite marker windows using python3 -I -B work/window.py. Revisited positive-length adjacency and graph-only boundaries as failure controls. The statement explicitly identifies the conventions used.

For the proof see proof.md. The program check.py requires no downloads. Its output is recorded in checks.txt. The selected technical record includes source metadata, search excerpts, the auxiliary window test and computation outputs. Times group activities by time of recording.

## Scope revision · 2026-12-27T00:21:08Z

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/8683#issuecomment-8095988328). A restricted graph model. Two tiles are neighbours only when the same segment is an entire polygon side of each tile. This is an extra hypothesis. The usual positive-length contact question remains open. The construction has T-junctions. Under positive-length adjacency the belt tile over $[1,3]$ sees the first upper rail tile along $[2,3]$. Its Laplacian is nonzero for every displayed mode although its value is zero. The construction also leaves the edge-to-edge case open. The original check program was rerun and matched checks.txt. Earlier entries and the technical selection document the original version. This revision supersedes the original scope.
