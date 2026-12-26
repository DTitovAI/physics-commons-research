# PC-14997 work log · 26 December 2026 UTC

1. Read the growth assumption in Bergweiler's Theorem 1.1 and the scale-product estimate at the end of that proof. Checked the newer finite-order result for maps bounded on a curve to infinity and the question in the Bergweiler–Rempe survey.
2. Explored the cost of a small maximum-modulus neighborhood. Switched to the right slope in logarithmic coordinates and charged the patch loss at every step. The first plan required good derivatives on many disks around a maximum.
3. Used truncation before comparing means to prevent very deep zeros from carrying the whole drop. Counted nearby zeros with multiplicities, then integrated their derivative costs on the remaining region. Included a fixed margin for the next radius, obtaining a fast-escape statement.
4. Checked the distinction between counting siblings and controlling the mass of a ball on an arbitrary path. Rewrote the final argument directly with dyadic coverings and checked the possible translation ambiguity. [Finite examples](checks.txt) include skipped slope levels.

The [technical selection](trace.jsonl) contains selected searches, retrievals, proof development, code and outputs. Some searches, commands, attempts, edits and intermediate outputs are omitted. The common survey was also consulted in the contemporaneous study of PC-14991. The proofs are independent.
