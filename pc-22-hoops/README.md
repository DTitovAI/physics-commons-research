# PC-22 · Two counterexamples to a geometric hoop criterion

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000022/) · [Written proof](proof.md) · [Internal checks](review.md) · [Development notes](log.md)

This is a negative result about the optimized ratio of four pi times Hawking mass to maximum Euclidean shadow perimeter, with positive intrinsic curvature and outward mean convexity. A value above one can occur without any MOTS. A strictly stable outermost MOTS can coexist with a supremum strictly below one. These are statements on initial data. Different masses, admissible surfaces, hoop prescriptions and event horizons are beyond the claim.

## Reproduction

Read `1–2 for the choices, normalizations and energy condition. Section 3 proves failure of sufficiency. Sections 4–6 prove failure of necessity, including optimization over all admissible surfaces. Section 7 compares prior work.

Run `python3 -I -B check.py` with standard Python 3. The expected [output](checks.txt) checks rational specializations of the comparison identity, the leading sign in §3 and the distinct linear coefficients in §6. The tests are auxiliary. The geometric proof does not infer an inequality for a continuum of surfaces by sampling.

The registered [PC-22 package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000022) targets the closed cubic null-shell milestone. Its command `python3 -I -B tests/verifier/check.py PATH_TO_THIS_DIRECTORY` gives the [raw verdict](check_output.txt) with `valid=false` because it looks for a quadratic majorant certificate in `certificate.json`. No certificate for that earlier milestone is proposed here. That checker cannot evaluate this manuscript. Written mathematical review is requested.

[Technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical record is a selection with UTC timestamps. It includes method development, successive proof sections, selected source and comparison details, and local tests. Some searches, commands, attempts, outputs and edits are omitted. Local environment identifiers have been removed. It is incomplete.

OpenAI Codex assisted with research, derivation, testing and writing. Text and data are offered under CC BY 4.0 and code under Apache-2.0.
