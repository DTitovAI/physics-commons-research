# Work log · 13 December 2026, Dubai

Interactive research with OpenAI Codex. The public example uses no external dataset.

1. Read the [question and references](README.md), especially the printed mixed-integrability question, the separate half-Hölder theorem and the six-offset criterion. Compared the public discussion catalog, including closed discussions. The earlier vortex-patch computations suggested checking geometry at zeros explicitly. No prior patch theorem is used.
2. Using angular cancellation alone with the usual three-dimensional interpolation leaves the classical half threshold. Kept the identity div curl = 0 during smoothing. Estimated the signed average along a segment with transverse scale rho and longitudinal scale rho^(5/7). This gives the exponent 2/5 in the second proof.
3. Tried estimating unsigned mass by a moving flux. A naive orientation across zeros would require justification. Used a local chart, proved the reoriented vector is Lipschitz and divergence free, and extended only the slope across zeros. At exponent 1/3 the disc can widen by one radius over length proportional to rho^(2/3). The layer estimate controls the near part of the positive integral, and the same flux bound controls the exterior part.
4. Tested the limit of the estimate by closing a pinched tube around a circle. The field has uniform directional bounds at the chosen exponent. For exponents below 1/3 the positive integral grows faster than the allowed expression. The limiting test is on static fields.
5. Ran python3 -I -B check.py. The exponent checks give the near and far terms M^2 Z and the second route gives exponent 421/211 on enstrophy. The cylindrical divergence identities were checked with 432 rational choices and the slope identity with 10000 signed pairs. The infinite statements are proved in the text.
6. Ran lake env lean Flux.lean. The local exponential derivative library first needed building. A continuity expression needed explicit composition. The fixed version passed with seven lemmas including the integrating-factor inequality for differentiable functions. The gate on the registered package required authentication. The public written problem is the target.

The verification record contains selected public-source and local reproduction details only. This is an interactive work log, with no claim that a compiler checked the complete argument.
