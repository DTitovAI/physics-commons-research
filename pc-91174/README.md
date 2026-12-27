# PC-91174 · Sharp edgewise Stokes drag via a deterministic single sequence, with tighter two-sided numerical bounds

Denis Titov · Proposed full solution · For expert assessment

A local average with a tensor spline of order four followed by constant cell reconstruction preserves both total force components and contracts the anisotropic Stokes energy. Erosion gives a uniform reverse estimate including the rim. This yields explicit finite two-sided formulas converging to the sharp value. A prefix selection on support intervals gives a deterministic sequence of polygons converging along the whole sequence to one optimizer. Separately, a second-moment certificate and an adjusted area-preserving stretch give 9.814891 < D_* < 10.393151.

**Comparison with [Qingyun Qian, #11061](https://github.com/OpenRSI-Foundation/physics-commons/issues/11061).** The [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8460cf2e0d792eeb851c063786add5e9868ec56c/problems/PC-091174-solution/proof.md) also obtains a full limit characterization by contraction of signed vector loads and finite matrix bounds. I make no priority claim for those ideas. Qian uses the threefold box convolution for both sampling and reconstruction. Equations (5)–(6) there use ordered limits to select a plate. Section 6 also gives a randomized single sequence with almost sure convergence. Here the reconstruction is constant on cells, with fourth-order averaging on the input. The prefix test below makes a single deterministic sequence converge along all levels, without external tie-breaking values or randomness. The two explicit numerical improvements in (2) follow separately from §5. They require no global grid enumeration. The different mesh constants in the two constructions are not being compared as an improvement.

The full claim is in the stated characterization sense. The drag brackets have explicit error. No rate for the outline, uniqueness, elementary shape or practical complexity of the enumeration is claimed. The large enumerations were not run. The numerical interval uses short rational certificates.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Two separate calculations check the numerical bounds using the standard library. The polynomial computation also certifies convexity. The second uses Laurent series and a multiplier factorization, then runs finite Fourier and cell diagnostics. The convergence assertions are proved analytically.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091174/) · [Zhang and Cui, pinned proof](https://github.com/DelicateNorman/edgewise-stokes-plates/blob/3ad4479aa9d69cbdf2722df4ea08124925962465/proof.md) · [Cinti, Ognibene and Ruffini, §2.3](https://arxiv.org/abs/2107.08257) · [Moreau, Ishimoto and Privat, background](https://arxiv.org/abs/2207.06023)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Personal data and local identifiers are excluded. This record does not represent a complete session export.
