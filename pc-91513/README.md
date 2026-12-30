# PC-91513 · Strict thermodynamic stability below unit isoperimetric ratio with an AdS soliton reference

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91513 · Can an AdS black hole violate reverse isoperimetry and satisfy all four strict local thermodynamic stability inequalities?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91513) · [Proposal #14688](https://github.com/OpenRSI-Foundation/physics-commons/issues/14688) · [Surya, Schleich and Witt, equations (5)–(7)](https://arxiv.org/abs/hep-th/0101134)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes, using prescription 1 with the energy measured above the smooth soliton in the same marked toroidal boundary sector. Regularity fixes the reference radius $r_s=4\pi L/(3Y)$ at fixed angular period $Y$. The fixed data include the physical charge for the compact angular generator. At $Y=4\pi/3$, $X=2Y$, $\sqrt\gamma=6/5$ and $\rho=5^{1/3}L$, the solution has $\mathcal R^3=4297/4320$, $\kappa_T>\kappa_S>0$ and $C_P>C_V>0$. These strict inequalities persist in an open neighborhood at fixed angular momentum.

## Relation to prior work

Xiaotian Li asks for one admissible state. The card points to Conjecture 1 of Mann, Pourhassan and Dehghani, and to the seven-dimensional example of Goldstein, Jejjala and Nampuri. I use four-dimensional vacuum gravity. The regular cap and static relative energy come from Horowitz and Myers and from Surya, Schleich and Witt. The contribution here is a strict overlap of the volume and response inequalities for a compact boosted quotient in that ensemble.

The main point for review is the mass convention in §1. The reference is selected before varying pressure, with no independently adjustable subtraction length. Assigning zero energy to the massless Poincaré quotient instead gives $\mathcal R^3=4513/4320$ at the same state. Please check the angular charge in (3) and the pressure derivative in (5). The claim concerns the specified toroidal end and the four response tests only.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The check uses exact rational log Jacobians at fixed angular charge. It evaluates the exhibited point and compares the formulas on 2,040 additional parameter sets. The physical admissibility of the mass convention requires review. The catalogue lists expert review and provides no automatic checker.
