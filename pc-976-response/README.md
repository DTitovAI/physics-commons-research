# Weak response and orientation in a spinorial quasi-local mass

**Partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976).** The physical tests studied here are additional ways of comparing candidate observables. In particular, the flat cancellation requested in the problem is only one direction of a rigidity statement.

## Results

* [Theorem E](response.md). At fixed area and in supplied normal frames, two smooth families agree exactly in four signed levels and two residual singular values. One forces the nonnegative round Misner–Sharp reading. The other requires a different first-order proper matter mass. In the calibration of [#14293](https://github.com/OpenRSI-Foundation/physics-commons/issues/14293) the slope error factor can be arbitrarily large, already on time-symmetric ellipsoids. This test goes beyond the earlier claims.
* [Theorem W](proof.md) and [the calibrated pair](choice.md). The missing factor is recoverable to first order from the mean absolute alternating product of the two normalized spinors. We derive the matter four-vector in the rest frame of the mean observer around flat graphs. The corrected residual version keeps nonnegative spherical matching on both orientations and both aligned infinity limits on its domain. Local spin-area axioms determine the normalization. [The nonlinear freedom](audit.md) survives it.
* [Theorem S](sides.md). On compact connected acausal Minkowski cuts with full induced data and the appropriate spin lift, the strict boundary count distinguishes which side is rigid. The outward conclusion is due to Kazaras, Khuri and Lin. For the reversed normal we construct a smooth strict dominant-energy filling with all prescribed boundary data, including both second forms. The old residual zero persists. [A signed alternative](choice.md) strengthens the zero test at the price of inward spherical matching. A further family enforces a local zero-mass converse by changing measured momentum.

**Domain.** Connected smooth compact spin fillings in three spatial dimensions, connected smooth boundary, induced lift and prescribed smooth normal observer. The new normalization needs an isolated signed pair with positive mean unsigned spin area. The round calculation uses a symmetry-adapted frame. No universal finite-field observer selection, unrestricted strong-field regularity or uniqueness of the physically correct mass is claimed. The strict filling result and the impossibility in E do not require computing the new normalization.

## Prior work and inputs

* [P, full boundary operator and sign and flux lemmas](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md), [#13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531). In particular §§2–4 and 6. See [Bär and Ballmann](https://arxiv.org/abs/1307.3021) for elliptic boundary tools. The signed and capped prescriptions there differ.
* [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352) for the earlier one-sign construction and [#14187](https://github.com/OpenRSI-Foundation/physics-commons/issues/14187) for the spin lift and unrestricted observer obstruction. Here the lift and observer are fixed inputs. [Bo Chen's #1809](https://github.com/OpenRSI-Foundation/physics-commons/issues/1809) concerns a Bartnik extension problem.
* [C, previous four-level calibration](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/round.md) and [its interpolation audit](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/audit.md). The inward round counterexample, nonlinear interpolation, and geometry of the second crossing precede the present work. We add the weak-field obstruction, changed scale, quadratic defect at the switch and the reversed general fill-in.
* [G. Bergqvist (1992)](https://doi.org/10.1088/0264-9381/9/8/012), especially Corollary 3, and [our earlier explicit comparison](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/comparison.md). The use of linearized and spherical checks and the existence of many spinor constructions have long precedents. [Audit D](audit.md) compares only the explicitly specified family on its common domain. [Szabados (1994)](https://arxiv.org/pdf/gr-qc/9402005#page=10) explains the constant symplectic product for suitable holomorphic spinors and distinguishes the two zero tests. See also [his review of quasi-local observables](https://doi.org/10.12942/lrr-2009-4). The weak-field convention in (3) specifies how to compare nonconstant observers.
* [S. A. Hayward, equation (4)](https://arxiv.org/pdf/gr-qc/9408002#page=4) for the round mass. [Blau and Rollier](https://arxiv.org/abs/0708.0321) for the Brown–York and Misner–Sharp relation on round static data. [Anco, (3.22)](https://arxiv.org/pdf/gr-qc/0402057#page=21) for the Hawking comparison. [Karpukhin, Métras and Polterovich, §1](https://arxiv.org/pdf/2308.07875#page=3) for the first intrinsic Dirac inequality on the sphere and equality case.
* [D. Kazaras, M. Khuri and M. Lin, Corollary 1.6](https://arxiv.org/pdf/2508.17585#page=6) for the rigidity side. For neighboring questions, [S. Raulot](https://arxiv.org/abs/2609.08720) studies estimates on spacetime mean curvature, and [A. Ellithy, V. Kakkat and S. McCormick](https://arxiv.org/abs/2611.33076) give sufficient fill-in conditions with an inner MOTS boundary. Our construction uses reversed flat boundary data, no inner boundary and a deformation fixing the whole first metric jet. We make no general priority claim.

## Checks

Run in this directory with Python 3, assertions enabled. Only the last program requires NumPy.

~~~sh
python3 -IB check.py
python3 -IB constraints.py
python3 -IB frames.py
shasum -a 256 -c SHA256SUMS
~~~

Compare [scalar output](check.txt), [geometric identities](constraints.txt) and [frame output](frames.txt). The proof is analytic. [Audit](audit.md) describes what the programs check and where they stop. [Log](log.md) and [selected records](trace.jsonl) document the work. OpenAI Codex assisted with research, proof writing and verification. Text and data under CC BY 4.0 and code under Apache-2.0 on publication.

## Comparison with earlier work

[Dougan and Mason, Phys. Rev. Lett. 67, 2119 (1991)](https://doi.org/10.1103/PhysRevLett.67.2119) already obtained the standard round-sphere values and the correct linearized limit for their quasi-local constructions. See also [Szabados, §8.2.4](https://doi.org/10.12942/lrr-2009-4). Those two checks alone carry no priority claim here. The question in Theorem E is what information the specified seven readings retain for the calibration of #14293, in supplied frames. The weak-field correction in Theorem W addresses that loss of information. It does not establish a unique physical prescription for arbitrary surfaces.
