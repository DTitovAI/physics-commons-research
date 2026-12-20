# Technical log · PC-90468

20 December 2026 UTC. [Proof](proof.md) · [Checks and references](review.md) · [Reproduction](README.md)

The exact local checks stress neighboring tight edges and the cyclic cut. The initial attempt to certify every Bernstein coefficient as negative is included as a failed test. The corrected test uses bisection. The geometry uses no numerical threshold. The proof takes the projected polygon and cancellation idea from the proposers' note.

## Selected records by time of entry

2026-12-20T10:37:52Z · Read Zhang and Cui §§8–14, arXiv:2005.01422v2 and 2506.22019v2. The boundary eigenvalue c h is too small compared with d^2 h^2. Instead use the exact sampled viewing polygon with F_i >= 0 and create a continuous positive-area vector on it. A zero eigenvalue in the interior gives an exact zero by first variation. Use the future component defined by projected perimeter. At a boundary point use their triangle minus a cancelling pair on a tight edge. q0 negative of order 1/h. Interpolate only two such choices at once around the boundary, and combine with the interior by convexity of the chosen cone. Test adjacent pairs and shared edges by the primitive formula. A disk zero for the horizontal component should leave a positive vertical vector, enough for regular correction. Check whether degree can be removed under purely discrete hypotheses.

2026-12-20T10:40:54Z · At an exact zero edge let w_i+w_{i+1}=1 and sum w_j(P_j-c)=0. It costs exactly zero in q_c. Split w into an atom and a multiple of the adjacent difference. In q_0 the square term is −Θ(h^{-1}), the bilinear term for two distinct adjacent differences before scaling is a cross product of two chords, O(h²), even with one shared endpoint. Each difference paired with any point atom costs O(h). For the same edge w_i has fixed sign along its facet. Use linear interpolation between two local choices along a subdivided boundary. No accumulation of n cross terms. Horizontal correction directions can use the full turn and derivative of JP, so the approximate cone near grazing is not needed.

2026-12-20T10:51:45Z · An initial unit test imposed negativity on every Bernstein coefficient of the interpolated vertical area, a stronger condition than the estimate requires. The middle coefficient is +2/9 at all four mesh sizes, while both endpoints are below −4/h. A single exact bisection tests the sign on the whole interval. This exposes why the proof bounds the mixed contribution in magnitude and retains the sum of squares of the two weights.

## Verification

- `python3 -B check.py` with the Python standard library. [Final output](checks.txt).
- `lake env lean Auxiliary.lean` in a Lean 4.35.0 environment with Mathlib. [Final report](lean-report.txt).

[Selected technical record](trace.jsonl) contains timestamped scientific notes, source metadata, successive technical files and selected test commands with their output. Earlier versions are superseded by the final files. It omits some searches, initial experiments, intermediate edits and command output. Some entries summarize prior steps. It is an incomplete record. No separate external review is claimed.