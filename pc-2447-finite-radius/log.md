# Development of the criteria

## Scope and attribution revision · 2026-12-25T20:02:29Z

The claim is now partial. Theorem 1 gives affirmative certificates with no guarantee of termination on negative inputs. Theorem 2 compares all continuations at a prescribed physical depth. Section 5 explains the overlap with [Alarcón, García-Melián and Quaas, Theorem 1.1, p. 131](https://journals.sns.it/index.php/annaliscienze/article/download/448/438#page=3) and [Qingyun Qian’s revised proof for #7059](https://github.com/QingyunQian/OpenProblemHunter/blob/feeb457596e328e4c5714440285e1d0ab21ae273/problems/PC-002447-result/proof.md). It checks the Newtonian powers and identifies the fixed-depth matching argument as the additional step. The original program reproduced the recorded output exactly. The finite checks do not verify the matching theorem.

The unchanged technical record documents the earlier version. This log, README, proof and review give the revised scope.

## Original development

* Replaced the singular central coefficient by a normalized ball average and used squared radius. Worked backwards from the strict exterior drop inequality. The lists needed two bounds of opposite slopes for a common central interval.
* To separate information at the cutoff from the full profile, tested the ratio of mass to radius on a positive global solution. This gave an integrability obstruction without monotonicity of that ratio. A converse for **all continuations** needed a way of changing the core while keeping the small-argument data fixed.
* Fixed the central depth before varying the core. A translated compact core and a small background provide a matching parameter. The weighted difference estimate for the exterior was needed because the profile may have no simple upper power bound. Restored the exact germ by scaling both mass and radius.
* The first rational search stopped at radius one. None of six mesh resolutions crossed the strict terminal threshold by then. Extending the search through radius two produced certificates at resolutions 8, 16, 32 and 64. The 11-cell witness at resolution 8 works for all three kernels. The lower resolutions 2 and 4 still do not certify the example. A finite search failure has no negative implication.
* Checked the rest-energy shift directly against the momentum formula. The physical matter boundary and the literal zero of the raw relative potential have separate tests. A Newtonian infinite-radius solution checks the distinction between mass and radius.
