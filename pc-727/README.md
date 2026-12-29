# PC-727 · Far-field matching in steady planar flow past an obstacle

**Partial result for mathematical review.** [PC-727](https://openrsi.foundation/openrsi-physics/#commons/p/PC-727) asks for a no-slip steady unforced flow with finite dissipation and prescribed nonzero velocity $b$ at infinity, for every positive viscosity $\nu$ and every smooth bounded simply connected obstacle. Our argument leaves this existence question open. The key issue is whether the actual limiting velocity $a$ of an exterior solution equals $b$.

For a fixed Leray subsequence we give an equivalent test using a single cone of velocity directions. For two different auxiliary approximations we restrict where a mismatch could come from. The most specific exclusion concerns a pair of opposite vortices escaping downstream in the weakly damped approximation. It has **additional hypotheses**.

## One downstream pair

Consider the [uniform drag approximation (U1)](followup/uniform.md). Suppose a single intermediate scale $s_k\to\infty$, $s_k/R_k\to0$ carries an axially displaced, scaled copy of a variational Sadovskii pair in its stationary frame. Its entire support lies downstream with a strictly positive gap from the collapsed obstacle. All escaping profiles on scales separated from $s_k$ on either side are constant. See [the two scale gaps](advance/wake.md), [the edge hypotheses](junction/routing.md) and [the variational class](junction/geometry.md) for the precise assumptions.

The two stream levels $a_k,b_k$ where connections switch at the front and rear must satisfy
$$
 0<c_1\le \frac{|a_k-b_k|}{\sqrt{\nu/s_k}}\le c_2<\infty
$$
eventually, with constants for the sequence. These levels are unrelated to the velocity vectors $a,b$. In scaled coordinates their difference is the signed integral of the transverse velocity along the axis between suitably chosen points approaching the two vertices. The endpoints can move with $k$. Reflection symmetry of the **viscous approximants** would make that integral zero, excluding this profile. Symmetry of the obstacle or of the limiting pair alone does not suffice.

The proof has three main steps.

1. The [incoming wake](advance/wake.md) has a transverse curl profile given by a derivative of the heat kernel, with coefficient fixed by the physical enstrophy. The [peak estimate](advance/amplitude.md) by itself does not give the exclusion.
2. [Transport through both stagnation points](junction/routing.md) gives a heat equation on the arcs, two switching levels and two circulation constraints. Both switching levels are bounded on the scale $\sqrt{\nu/s_k}$. If their scaled limits agree, both must be zero.
3. The [geometry and power estimate](junction/geometry.md) would then imply $1\ge 4/\pi$. Conversely, the [reduced transport equations](junction/limits.md) admit unequal thresholds in either order for the required strengths. This last result concerns the reduced system only. It constructs no viscous flow.

A sufficient next estimate would be an $o(\sqrt{\nu/s_k})$ bound on the logarithmic integral of the reflection-even part of the vorticity in [equation (16)](junction/geometry.md), uniformly for the moving endpoints. The bound on the remaining region is missing. Other profile shapes, a vanishing gap, and interacting scales also remain open.

## Which results apply to which flows?

| Approximation | Conclusion and proof |
|---|---|
| Fixed velocity $b$ on expanding circles | [Theorem 1 and Proposition 2](proof.md), §§1–5. For a given converging sequence, $a=b$ iff the area fraction in one fixed cone separated from $b$ vanishes uniformly on escaping annuli. A block estimate controls cumulative drift through arbitrarily many annuli. |
| Penalized traction on the outer circle | [Theorem 4, Corollary 5 and Proposition 6](proof.md), §§6–8. With $\alpha_R\to\infty$ and $\alpha_R/R\to0$ the disk-scale velocity converges to $b$ in every finite $L^q$, $1\le q<\infty$, and the absolute boundary error tends to zero in $L^2$. Matching can still fail at intermediate scales unless the remaining obstruction is excluded. |
| Unforced intermediate rescalings as specified in the [profile proposition](followup/profile.md) | For each fixed direction the vorticity has at most five constant pieces on each interval of nonzero transverse velocity on almost every parallel line. Nonconstant profiles require jumps of a specified sign. For either disk family, if $s_k^2/R_k$ stays bounded, jumps can occur only at the stream value of the solid, by §7. |
| Whole exterior with drag $\nu R^{-2}(u_R-b)$ | [Construction (U1) and identities (U3)–(U4)](followup/uniform.md). On every escaping scale up to $R$, vorticity has local $H^1$ regularity away from the obstacle's stream value. Failure of matching requires a signed jump at that value. |
| Traction and drag, with their respective sets of scales | [Reversal test](followup/chain.md). If every nonconstant profile reverses the direction of the outer mean without reducing its speed toward the center, matching follows and all such profiles are constant. This excludes a hierarchy made solely of these reversals. |
| Drag, separated pairs | [Upstream exclusion](advance/gate.md) under the larger-scale assumption there. The downstream result above requires isolation on both sides and uses the variational geometry. |

The two auxiliary constructions share estimates with the fixed-velocity problem. Their boundary or volume terms differ. The downstream conclusion has only been derived for (U1).

## Review and reproducibility

- [Prior work and limits of comparison](sources.md) · [development record](log.md) · [selected technical events, UTC](trace.jsonl) · [file digests](SHA256SUMS)
- [Review of the base argument](review.md) · [checks of the junction argument and dependencies](junction/review.md)
- [Registered theorem](submission/README.md) · [verbatim checker output](check_output.txt). The checker returned `valid=false` because no Lean proof of full existence is supplied. It did not evaluate these partial results.

Run the following from this directory with Python 3 and its standard library. The scripts test algebra, signs, constants and limiting examples. They cannot establish compactness or passage to the limit in the PDE.

~~~sh
python3 -I -B check.py
python3 -I -B stress.py
python3 -I -B followup/control.py
python3 -I -B followup/verify.py
python3 -I -B advance/check.py
python3 -I -B junction/check.py
~~~

Saved outputs in order are [base identities](checks.txt), [stress examples](stress_output.txt), [jump tests](followup/control.txt), [drag and reversal tests](followup/verify.txt), [wake checks](advance/check.txt) and [junction checks](junction/check.txt).

Denis Titov · Independent researcher. The development record describes the role of OpenAI Codex.
