# Work log · PC-90359

1. Compared [#3321](https://github.com/OpenRSI-Foundation/physics-commons/issues/3321) and [#3396](https://github.com/OpenRSI-Foundation/physics-commons/issues/3396). A common mesh or a homogeneous quadratic corner cannot be assumed for the larger class. Kept the potential and the signed maximum.
2. A plateau can make the second-derivative equation vacuous. Tilt the height before taking the maximum, remove critical values and pass to zero tilt on fixed rectangles. Uniform convergence alone does not preserve an a.e. derivative identity.
3. Order the possible vertical slopes on strips. A differentiable lower support forbids downward switches. The mixed rectangle estimate at the corner contradicts a positive slope sustained on the strip.
4. For a finite budget, interpolate transverse moments in the beam coordinate and count sign changes using original projected vertices. Test the opposite extreme with even and odd subset translates. For stability, exact volumes need not be semialgebraic, so use successive one-variable level lengths.
5. Ran python3 -B check.py. All 2,401 determinant tests, 6,250 tilted rectangle tests and 2,186 nonzero slice patterns passed. A top-degree test polynomial extrapolates from 59 values and fails from 58. Two fields of 128 disjoint cubes each have identical projections along eight tested beams.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
