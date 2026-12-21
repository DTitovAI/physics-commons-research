# Development record · PC-90519

21 December 2026, UTC. Source, checkpoint and test times are in the [technical selection](trace.jsonl). Some descriptions below summarize earlier actions.

1. Read the public question and the source survey. The small-degree trace test suggested by pairwise products already appears in the Zenodo paper by Henriksson. Checked its timing search and the related paper of Colleluori. Restricted the new claim to quantitative construction.
2. The initial idea was a product of narrow phase windows with an absolute Fourier error controlled by the algebraic norm. Bounding the entire error by the small mass of a phase box would introduce an unnecessary dimension penalty.
3. Switched to sine coefficients and the mean loss weighted by the window. Tested the sign under a resonant relation. Triangular sampling permits a relative bound for each nonnegative observable separately. Collected all coincident frequencies before applying the spacing estimate.
4. Fixed the dyadic margin and time grid. A rational scan gives a fully specified cost. A separate interval subdivision uses geometric block averages and avoids scanning up to the physical horizon. Recorded the precision budget for the rectangle construction.
5. Ran `python3 -B check.py`. All eight positive tests passed, the wrong sign failed the mean comparison, and the eight-site obstruction had odd sum $-3$. Checked the times independently by numerical matrix exponentiation and added a sine-eigenbasis diagnostic to the script. [Results](checks.txt).

The record includes selected technical actions, snapshots and test outputs. It is incomplete. Other searches, failed downloads, exploratory calculations, some intermediate edits and session context are omitted. File times identify versions only. No external verdict is claimed.

Added a rank-three corner transfer check. An exploratory search used odd multiples of pi with simultaneous phase residuals for sqrt(2) and sqrt(5). The retained winding is 10497. Exact rational enclosures then certified the candidate independently of that search.
