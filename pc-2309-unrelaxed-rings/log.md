# Work record

26 December 2026 UTC. [Selected events](trace.jsonl) contain source retrieval metadata, searches, mathematical notes, snapshots, check commands and their output. Some intermediate actions and outputs are omitted. Personal information and environment identifiers are excluded. The selection is incomplete.

1. Read the public question and [the source](https://arxiv.org/abs/2611.15783), in particular (A), the admissible repair moves in Appendix C.2, the bias argument of Appendix D and the shape and continuum calculations of Appendix E.
2. Use cumulative mass to express the midpoint error. A bound only on the total number of edits misses both long polar interactions and seams created at endpoints. Introduce the comparison strip at $L^{3/5}$ and a truncated run weight at $L^{1/5}$. In the final version of Section 2 the local replacement moves halfway toward the ideal, avoiding any overshoot.
3. Separate the estimated polar costs before expanding the bulk shape. Test repeated labels at distance greater than one, the effect of deleting the gcd and the coefficient obtained by differentiating the optimized cost.
4. Ran `python3 -I -B check.py`. Nine finite chord comparisons pass at absolute tolerance $2\cdot10^{-9}$. The coefficient evaluates to 0.0262250631. The reported residuals are [finite examples](checks.txt).

Internal proof check only. The standard eta transformation and the special value as printed in the source are used without rederiving the Chowla–Selberg formula.
