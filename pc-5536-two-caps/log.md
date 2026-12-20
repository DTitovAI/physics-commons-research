# Technical log · PC-5536

20 December 2026 UTC. OpenAI Codex assisted with research, writing and tests. [Sources and scope](review.md).

Follow-up to #2318. A separate offline Codex analyst suggested a star of paired states. A preliminary internal note used a Weyl star with a local spectator. The comparison covered Han #261, Kim et al., spectral small-incremental entangling and sharp rate constants. A preliminary NumPy/SciPy scan of the reflected function used seven values of the index parameter through 0.999. The final test also checks arbitrary flag inputs and the ladder derivative. Lean covers only combination of the scalar budgets and a cancellation.

## Selected development notes in order of recording

2026-12-20T10:05:32Z · Checked Han #261, our #2318 and an earlier internal method note prompted by a star coupling. Project each product output to the two orthogonal complements. The rank budget drops from d^2 to d^2-1. Weyl operators and a flag for each traceless operator appear to attain both endpoint bounds at once. Test equality constraints for equal active dimensions, and consequences away from the endpoints.

2026-12-20T10:12:48Z · For the single-frequency optimum of #2318 eq. (5), let h=arcosh K beyond the spectral plateau, mu=cosh(th)/sinh(h), nu=L_t(h)-mu cosh(h). A single sine witness fails for large h and t=0. Instead on [0,h] fit F=a(L_t(y)-b sinh y), b=cosh(th)/cosh h, a chosen so F(h)=nu. Its odd harmonics have alternating signs with modulus sum nu, by integrating twice. Error over cosh y on the first interval has derivative sign given by (1-a)(cosh(ty)cosh y-L_t(y)sinh y)+ab, decreasing with unique zero h. Reflect about h and continue antiperiodically at 2h. L_t(s)<=sinh(s) handles both sides past h. This should solve the unrestricted-support variational problem exactly for every cap ratio, with a finite dimension upper corollary via the projected budget.

## Checks

- Run `python3 -B check.py` in this directory. [Output](checks.txt).
- Run `lake env lean Auxiliary.lean` with Lean 4.35.0 and Mathlib. [Report](lean-report.txt).
- Use the [OpenPhysics-Bench task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) verifier with the argument pc-5536 from a parent directory. [Output](check_output.txt) records the absence of the complete formal solution. The written strengthening uses the public statement.

The [technical record](trace.jsonl) contains selected timestamped notes, source metadata, technical file versions and verification commands with outputs. Earlier file fragments are superseded by the final version. Some searches, preliminary attempts, intermediate edits and command outputs are omitted. Earlier work is summarized separately. No external mathematical review is claimed.
