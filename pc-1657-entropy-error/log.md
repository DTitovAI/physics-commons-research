# Technical work log

13 December 2026, UTC. [Selected events](trace.jsonl) record the technical comparison, calculations, file construction and checks.

1. Read the catalogue and the all-strip hypotheses, Bressan's question and the AIM 367 manuscript. Anonymous access to the scoped Lean package returned HTTP 401.
2. Recomputed Jin's pulse costs. Optimized the number of pulses at fixed total amplitude and selected the block sizes for one fixed datum against a proposed modulus. Bounded the converse using a decreasing test on the whole support, removing thin pulses and amortizing the fan area for wide pulses.
3. Used time-grid interpolation of a primitive to avoid pointwise differentiation of a weak error. Compared against a tilted backward fan. Kept the terminal entropy term as well as the spacetime term to control the height to the fifth power. Extended the argument to a single total entropy with several contacts by transporting in the interpolated mass coordinate.
4. Checked the nonquadratic covariance and signed inequalities, entropy compatibility, fan areas and scale formulas in rational arithmetic. Compiled nine local Lean lemmas. Repeated both programs and compilation. These checks cover selected calculations. The general-system question and official evaluation remain open here.
