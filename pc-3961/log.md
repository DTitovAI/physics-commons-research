# Research record · PC-3961

Dates and times are UTC on 2026-12-27. The accompanying JSON lines give event times. Only selected technical activity is included.

- Screened the open statement and the issue-title/body index. Read the introduction of arXiv:2610.13457, Theorem 1 and (6) in arXiv:2311.12246, the restatement (1.7) in arXiv:2607.21439 and the small-data background in arXiv:1809.04109. Literature queries included “viscous vortex filament corner”, “Giga Miyakawa vorticity measures self similar filament corner” and “polygonal Navier Stokes Oseen”.
- Testing only the vertex of a proposed binormal continuation would depend on that continuation. Instead examine a plane separating the two arms. The oriented sum of two half-ray convolutions has a strict peak deficit there. A plane alone has zero volume, so a pointwise check cannot address the error in (6). Thicken it into a slab and use opposite angles to cancel odd corrections.
- Apply a linear-growth measure norm and a time-weighted sup norm to the mild equation. A spatial weight with exponent −1/2 and a short-time weight 1/8 allow a power rate on the rescaled profile. Compare on the entire plane using escape from the arms separately.
- Ran `python3 -I -B check.py` and `python3 -I -B crosscheck.py`. Nine openings were sampled. At 90 degrees the sampled peak was about 0.863 against the linear bound 0.905 rounded up. A direct evaluation for a closed square gave the same limiting value at the displayed precision. The straight line has no strict gap. See [output](checks.txt).
- Rechecked the catalogue and open and closed submission texts. No same-ID predecessor found. The selected event file omits unrelated topic matches and includes proof drafts, test inputs and results. No external proof check is asserted.
