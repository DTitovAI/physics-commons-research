# Necessary contacts in the measurable FCC problem

Denis Titov · Independent researcher · [PC-1625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1625)

**Partial result for mathematical review.** A certified 14-contact competitor has perimeter below 16.963649 at inradius one. Every FCC minimizer needs at least 14 neighboring translates. At equality we identify the extra axial pair and all tetrahedral incidence types. With contacts restricted to the first two distance shells there are at least six tetrahedral junctions per period. Full proper cubic symmetry about the inball center is impossible.

The [proof](proof.md) uses flux, clearing near the ball tangencies, and a covering argument for convex hulls of incident labels. It leaves open which tile attains the FCC infimum and the comparison with every other lattice. A contact counts a distinct translation with positive common area, even for disconnected interfaces.

## Scope and references

* [Cesaroni and Novaga, fixed inradius](https://arxiv.org/abs/2407.07534), Sections 3–5. The qualitative failure of the rhombic dodecahedron and Kelvin's wire-cube idea precede this work. The new bounds concern a specified feasible deformation and the necessary contact graph. The sharp convex value is from [their parallelohedron theorem](https://arxiv.org/abs/2610.13975). [Challenge 557](https://github.com/OpenRSI-Foundation/physics-commons/issues/557) concerns the distinction between these questions.
* [Cesaroni and Novaga, local finiteness](https://arxiv.org/abs/2212.11545), Lemma 4.4, Proposition 4.5 and Theorem 4.9. [Leonardi and Maggi, Section 2](https://arxiv.org/abs/1505.06709) gives the cluster version of the three-dimensional local models. The obstacle repair and the tangency argument are included in the proof. Standard BV identities are used as background.
* The earlier [Problem 54 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/281) motivated testing a short list of distance classes for compatibility. Its six-dimensional density estimate is not used here.

## Local checks

Run in this folder with Python 3.9 or newer. The last command uses a Lean 4.35.0 Mathlib environment.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Profile.lean
```

The [rational check](checks.txt) bounds square roots and minimizes each distance quadratic, including interior critical points. [Lean](Profile.lean) independently verifies the 13 sloping segments by their Bernstein coefficients and checks the scalar flux implication. [Stress tests](stress.py) reject an infeasible version and enumerate the displacement cliques. See [report](lean-report.txt), [work log](log.md) and [selected technical events](trace.jsonl). The official checker targets global attainment and was unavailable. Neither the BV theory nor the full theorem has been formalized.
