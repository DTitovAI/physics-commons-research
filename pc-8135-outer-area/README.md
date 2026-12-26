# PC-8135 · Area at a rational outer billiard circle

**Proposed full solution to both yes/no questions.** At rotation $1/5$ the minimum can be strictly below the same-area disk value, and the two values can coincide for a nonellipse. The construction works for every reduced $p/q$ with $p\ge1$, $q\ge5$ and $q-2p\ge2$. Each table is for a single prescribed rotation. No conclusion is drawn for the remaining individual rotations with $q-2p=1$.

Move the supporting lines of a star polygon, keeping the contacts at the side midpoints. A correction of the angles closes the family exactly. Its action stays minimal and fixed. The table area varies in both directions.

[Proof and sources](proof.md) · [Internal audit](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` in this directory with Python 3.9 or later. [Expected output](checks.txt). The script illustrates the analytic sign calculation. The catalog calls for expert review.
