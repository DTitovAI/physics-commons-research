# PC-669 · Ancient states for the homogeneous Landau–Coulomb equation

**Proposed complete written proof, for independent mathematical review.** For a classical density between zero and one on the entire past interval, finite Coulomb-weighted mass at each individual time should force a stationary Maxwellian, including the zero state. No time-uniform bound on that integral, ordinary mass, positive moment, entropy or Fisher information is assumed. These are the hypotheses in [the public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-669) and [Silvestre, Conjecture 7.5](https://arxiv.org/pdf/2204.06401#page=24).

## Reading order

1. [Classification and normalized small balls](rigidity.md). A weighted pair entropy estimate gives a concentration bound with constants independent of the rescaled height. A first-doubling argument converts it to a fixed positive power bound, uniformly in the centre and on a controlled interval. The local Fisher step upgrades that power to two. Two dyadic series then exclude every infinite-mass profile at a nonzero slice.
2. [Local Fisher estimate](fisher.md). The pair rotation method and sphere inequality of Guillen and Silvestre are used for close pairs. The other pairs supply coercivity. A Hardy estimate at a radius depending on the cutoff absorbs the error at the boundary. The lemma assumes exactly the inputs checked in the first part and does not use classification.
3. [Finite-mass theorem](proof.md), Sections 1–7. Starting from a single finite positive mass slice, we recover a tail exponent strictly above two, uniform integrability of energy and entropy, and equilibrium. Section 8 is a supplementary argument for recurrent states.
4. [Bibliography and scope](sources.md), [development summary](log.md) and [review checklist](review.md).

[Logarithmic growth](growth.md) and [power growth](power.md) are earlier intermediate variants, kept to make the dependence on the final localization argument transparent. Neither is required by the complete proof.

## Reproduction

Run from this directory with standard Python 3 and assertions enabled.

    python3 -IB check.py
    python3 -IB angular.py
    python3 -IB cartesian.py
    python3 -IB replay.py

The first two outputs should match [checks.txt](checks.txt) and [angular.txt](angular.txt). The second compares two ways of computing the weighted first variation on rotation orbits with exact finite Fourier series. The third checks the same identity in fixed Cartesian coordinates on 15 rotation orbits and detects two missing-term controls, as shown in [cartesian.txt](cartesian.txt). The last command reconstructs the files from the selected technical operations in [actions.jsonl](actions.jsonl) without executing recorded commands.

[Shells.lean](Shells.lean) contains fifteen supplementary facts. To check them use Lean and Mathlib at the versions in [lean-report.json](lean-report.json), with the file in the Mathlib environment, and run the command shown in that report.

**Limits of verification.** These tests exercise algebra and scale estimates. Neither the full PDE proof nor the official Lean target has been formally checked. No independent acceptance, expert confirmation or originality determination is claimed.
