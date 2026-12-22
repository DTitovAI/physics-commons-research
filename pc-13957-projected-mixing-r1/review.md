# Scope, comparison and adversarial checks

## What is certified

This [requested correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/4283#issuecomment-7947352641) addresses the mixing and background assumptions of [PC-13957](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13957). We withdraw the full-solution classification. The [proof](proof.md) treats a fixed cell-local coupling and first takes volume to infinity at fixed time.

| Object | Bound | Scope |
| --- | --- | --- |
| Matrix element of $v_1$ to a specified singlet vector | squared modulus at least $5/22$ for every old level | outside the tower, energy unresolved |
| Energy-resolved projection of $v_1$ | weight above $1/8$ within 256 of the old energy | summed over outside eigenstates, any momentum |
| Projection of $V$ at cell momentum zero | weight above $m/8$ within 2048 | summed over outside eigenstates in that sector |
| Particular locally thermal state $\chi$ | explicit nonzero transition from $D_4$, exponentially small | reaches one energy and cell-momentum eigenstate |

A factor $g^2$ applies to the weights for the actual perturbation. The static density-one property in §5 does not bound the fraction of projected weight on thermal eigenstates. For example the counting argument survives removal of the interaction, despite independent-spin precession. Neither a thermalizing background within finer sectors nor a positive transition rate to a thermal bath has been proved.

## Attempts to falsify the construction

1. **Old invariant states.** Extensive leakage from one vector alone would be inadequate. The weight constraints in section 4 leave a one-dimensional kernel of the projected leakage map. The Hamiltonian takes its generator outside that kernel. The length-12 test also builds the constraints from individual bit flips and finds exact rank 12 over the rationals.
2. **A hidden old component in the thermal vector.** An independent count uses the $Y$ basis. Each Bell pair has opposite signs. For a specified ordered, non-antipodal $X_i Z_j$ to take $D_4$ into the Bell bra, the two initial signs must both be plus. Their partners are then fixed, leaving $2^{N-2}$ compatible Bell words. For the symmetric zero Dicke bra the count is $\binom{2N-2}{N}$. Including the projection of the Bell bra, the subtracted amplitude divided by the raw one is $4\binom{2N-2}{N}/\binom{2N}{N}=(2N-2)/(2N-1)$. Thus the small surviving factor in section 5 is real and essential. Single-site flips cannot bridge the two levels. At length 12, the full-vector calculation gives absolute coupling 0.0677659386.
3. **A finite recurrence mistaken for a nonzero limit.** The period is independent of $L$, the amplitude is exactly one and the observable is a local derivative. Its equilibrium value is zero in every stationary state. No estimate needs a volume-dependent observation time.
4. **Only a sign trick or nonlocal field.** The off-orbit test includes the chiral terms. It compares the entire Hamiltonian action with phase conjugation for positive and negative couplings. Deliberate changes to one dimer leg, to the thermal projection and to the entangling phase were rejected separately by the diagnostics. The unmodified numerical test uses doubles. No finite-size test proves the thermodynamic statements.

## Relation to prior work

* [O'Dea, Burnell, Chandran and Khemani](https://arxiv.org/abs/2007.16207) ask about asymptotic versus prethermal survival in their discussion. [Shiraishi and Mori](https://arxiv.org/abs/1702.08227) give a general embedding strategy. Here the triangles annihilate two distinct orbits while the field has exactly linear dependence on a single fixed perturbation.
* [Lin, Chandran and Motrunich](https://arxiv.org/abs/1910.07669) and [Mao, Sun and You](https://arxiv.org/abs/2602.21962) treat perturbative lifetime guarantees. [Gotta, Moudgalya and Mazza](https://arxiv.org/abs/2303.05407), [Kolb and Pakrouski](https://arxiv.org/abs/2305.17164) and [Lange and Fehske](https://arxiv.org/abs/2612.07243) treat different mechanisms or models. A diverging transient or a perturbation leaving original eigenvectors untouched would not by itself give the example here.
* The antipodal witness uses [Chiba and Yoneta](https://arxiv.org/abs/2403.12330). The subtraction and nonzero matrix element are proved here. [Mori](https://arxiv.org/abs/1609.09776) provides context on weak ETH in translation-invariant spin models. The elementary central-window argument here is included explicitly.

## Additional checks for the revision

The added calculations in [check.py](check.py) build all 13 tower levels for the twelve-site ring. They test the action of the local and global perturbations, antisymmetry, the energy moments, and translation of the projected sum. The smallest squared matrix element to the specified vectors was $0.2272727273$. A second test in the $Y$ basis sums the three-site amplitudes with exact outside multiplicities at lengths 12, 18, 24, 60, 120 and 600. The squared witness formula and overlap agree at all 840 levels across these sizes. The inequalities for all sizes follow from the spin identity, symmetry and the energy-moment bound in §4. The widths exceed the spectral span in the small test, so this is not a numerical test of large-system spectral concentration. No independent expert verdict is claimed.
