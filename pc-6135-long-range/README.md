# PC-6135 · Local triangular order and a long-range boundary correction

Proposed partial result for [the planar sufficient-condition question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/). The interaction is a steep Morse core and well plus a weak smooth attraction $-c(1+r^2)^{-s/2}$, $2<s\le3$. The restrictions on $c$ are severe. See (1) and the explicit smaller interval in the appendix.

- [Manuscript](proof.md). Sections 1–7 give stability, attainment, local crystallization around particles in free minimizers and an energy upper bound. Sections 8–9 prove the matching leading correction, including the inverse-cube endpoint.
- [Internal checks](review.md). An alternative coefficient computation, a check of the disk constant and limitations.
- Run `python3 -I -B check.py` with Python 3.9 or later in this folder. It uses the standard library and exact rational arithmetic. Compare [the recorded output](checks.txt). These are finite diagnostics.
- [Official program output](check_output.txt). The program requires a Lean proof for the planar Lennard–Jones 12–6 interaction. It stops at the missing Lean file. The mathematical claims here require written review.
- [Work log](log.md), [selected technical record](trace.jsonl), [SHA-256 manifest](SHA256SUMS). Verify the manifest with `shasum -a 256 -c SHA256SUMS`.

The earlier [rectangular result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9436) used several prescribed distances. This new family has a single minimum. No external verification of this manuscript is claimed.
