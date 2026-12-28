# Cubic diamond in free space from smooth radial pair forces

Partial result for [Physics Commons PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/).

For an engineered family in three dimensions we obtain stable free energies, existence at every particle count and unscaled particle-centered local limits of exact minimizers with the full rank-three period lattice of cubic diamond. There are two sites per primitive cell. Neither the contact network nor the density is prescribed. The first two radial forces need not vanish at their crystal distances.

A finite inequality selects the four-contact star. The second shell fixes the registration of successive tetrahedra. A centroid identity treats opposed shell forces, and averaging 24 local frames treats weak perturbations. The family includes analytic examples with an inverse-sixth attractive asymptote. For slower positive tail coefficients we also obtain a sharp energy correction through the logarithmic endpoint and a ball limit in the fractional range.

- [Theorem, proof and sources](proof.md) · §§1–2 define the family, §§3–6 prove rigidity and energy control, §§7–8 give the limits, §§9–10 contain examples and comparisons.
- [Internal audit](review.md) · independent implementations of the finite reduction within one workflow.
- [Work log](log.md) · [selected technical events](trace.jsonl) · [expected output](checks.txt) · [hashes](SHA256SUMS).

Use Python 3.9 or later with assertions enabled, from this folder. No third-party dependencies.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The last lines give the case counts 6, 13, 9, 1 and 6, 13, 9, 3. The latter tests the additional six-contact bases separately. [gram.py](gram.py) is an optional exploratory scan only.

The [official output](check_output.txt) records a missing Solution.lean. That program targets planar 12–6 Lennard–Jones. This is a written three-dimensional result with no Lean submission for that milestone, no general crystallization claim and no external verification to date.
