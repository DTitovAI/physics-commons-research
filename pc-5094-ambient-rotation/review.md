# Scope of the extension counterexample

The [PC-5094 statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5094) allows a counterexample under explicit field-equation hypotheses. Here the allowed source is an arbitrary analytic conserved stress tensor satisfying null energy. The [example](proof.md) defines it from the Einstein tensor with a cosmological term. Thus it tests exactly this weak hypothesis. It is local and has a compact spherical section. There is no claim about an event horizon, asymptotics, a prescribed matter Lagrangian, electrovacuum or vacuum.

[My earlier issue 227](https://github.com/OpenRSI-Foundation/physics-commons/issues/227) and its [proof](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/eddb17f86b533c148f4f4b064a7ece5c68953871/pc-5094/proof.md) concern a positive result on a rotating Nariai branch under vacuum assumptions, using the framework of [Zhou](https://arxiv.org/abs/2611.11495). The present result changes the source hypotheses. It leaves that branch untouched.

[Dunajski and Lucietti](https://arxiv.org/abs/2306.17512) and [Colling](https://arxiv.org/abs/2512.10200) provide context for intrinsic rigidity and the near-horizon geometry. The example has the intrinsic rotation as well as a symmetric near-horizon limit. The obstruction occurs in a higher transverse coefficient of the original metric. Other settings consulted for comparison include [Gutowski, Saelim and Wolf on extremal black holes](https://arxiv.org/abs/2508.08886) and [their eleven-dimensional classification](https://arxiv.org/abs/2606.27843). The argument uses no classification result for a fixed matter system.

## Failure tests

* A tilted section can add a nonconstant multiple of the null generator to a prospective extension. The trace of the first transverse Killing equation and an integral over the entire sphere eliminate it.
* Pointwise continuity of Ricci is insufficient at the two saturating lines. The zero-scale lifted boost eliminates mixed terms exactly. The first variations on the lines are strictly positive. A compact normalized bundle then gives common parameter bounds.
* The [arithmetic checks](checks.txt) sample rational stereographic coordinates and parameters. The argument covering every point and null direction is in Section 3. The [control](submission/certificate.json) and [checker output](check_output.txt) only repeat the old coercivity calculation in issue 227. Please evaluate the Killing and null-energy arguments separately.
