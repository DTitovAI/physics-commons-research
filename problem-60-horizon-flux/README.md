# An exact static AdS horizon identity across critical lapse levels

Denis Titov · Independent researcher · [Physics Commons Problem 60](https://openrsi.foundation/openrsi-physics/#task-frontier-sads-uniqueness) · Partial result for independent review

In the normalized static problem with round infinity and connected horizon, let $r_0$ be the area radius, $K_0$ its Gauss curvature, $\kappa$ the surface gravity and $\kappa_0=(1+3r_0^2)/(2r_0)$. [The proof](proof.md) gives an identity at arbitrary admissible surface gravity. It separates the known area gap into curvature variance, shear, tangential variation of the lapse gradient and a signed Euler term. The proof treats critical values and includes the global argument in the equality case.

If the integral of $(\chi(\Sigma_v)-2)/v^3$ above $v=1/\sqrt2$ is nonnegative, we obtain in particular

$$
 \int_{\mathcal H}(K_0-r_0^{-2})^2\le16\pi(\kappa^2-\kappa_0^2),
$$

with rigidity at equality and a stronger bound retaining exterior shear and gradient terms. No restriction on topology is imposed below that level. The general case of uniqueness remains open here. See the [literature and scope notes](sources.md).

## Reproduction

In this folder, with ordinary Python 3 and a Lean project using the Mathlib version in [the report](lean-report.json), run

~~~sh
python3 -IB check.py
python3 -IB replay.py
lake env lean Flux.lean
~~~

[Exact arithmetic](check.py) and [its output](checks.txt) cover the spherical family at selected radii and separate local models with nonzero shear and mixed terms. [Lean](Flux.lean) checks supporting identities and signs. The global proof is for mathematical review. The official checker requires the full fixed classification theorem. We claim no official score.

[Work log](log.md) · [UTC technical record](actions.jsonl) · [replay](replay.py). This is a selection of normalized research actions including source checks, intermediate calculations, file versions and verification results. Replay reconstructs the recorded files in memory, verifies the recorded edits and checks the Lean source hash. It does not certify the geometric arguments.
