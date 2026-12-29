# Internal review and reproducible tests

The analytic proof and the calculations were developed with AI assistance. No specialist certification of these new arguments is asserted. PC-976 has no automated verdict. The following are falsification tests and points for review.

## Tests of the proof

| Item to check | Potential failure | How the paper addresses it |
|---|---|---|
| Sign of the spectrum | A two-sided spectrum has no lowest level. A pair of parallel traces does not tell where the zero modes sit. | Fix a reference index in (3). Count strict negative levels, with nonpositive levels only on the complementary side in §4. |
| Reference and adjoint | A non-self-adjoint boundary problem could have an index offset. | The Green pairing gives the same zero-trace kernel at the reference for the operator and its adjoint. A separate graph deformation gives zero index again. |
| Variation of the cut | Compactness of the projection difference alone does not prove continuity of the ordered pair as metrics change. | Subdivide the connecting operator path at common gaps. Finite spectral projections at junctions keep their ranks for nearby data. |
| Flat domains with holes | A complementary kernel can survive on a cavity. | Charge at most two exterior solutions per cavity. Count at least two ambient boundary traces per boundary component. The exterior cut includes exactly the omitted zero modes. |
| Arbitrary flat fillings | A non-achronal spacelike domain need not be a global spatial graph. | Use (5) on the entire domain of the second rule. No graph argument is invoked for that rule. The reversed collar disproves an extra strict-rigidity assertion. |
| Momentum | An energy-only check can miss a sign error in the dipole. | Polarize the large-sphere matrix. With $p=x_3$ and $w=\nabla p$ the two Bondi shift terms average to $-1/3$ and $1/3$. Changing the second sign leaves $-2/3$. |
| Choice of normal | An external basis change preserves the determinant. A new normal field changes the spectral normalization. | On the unit round example the original signed level is $1/2$. A boost of $\log 2$ gives $(\sqrt{73}-5)/8$ in $(0.443,0.444)$. |
| Relation to the earlier formula | Eliminating a component may change the relative label even if it gives the right eigenvalue equation. | In (C1) the starting index is fixed by a strictly signed diagonal deformation. Only finitely many crossings of the Schur complement occur, with the same crossing signs and nullity. |
| Near zero inward expansion | Taking a fixed-data limit in (C2) could hide nonuniformity. | At the doubly marginal sphere the sequences in (C3) have the same smooth limit but incompatible limiting masses for #12352. This is a counterexample to continuity of any extension retaining all the former values. |

## Arithmetic

Run `python3 -IB check.py` and compare the output byte for byte with [check_output.txt](check_output.txt). No external packages or downloaded data are needed. The [program](check.py) checks the following facts.

* The scaled energy-condition margins on the warped solid torus are $23/576$ and $47/576$. For $q=L$ the first two **squared frequencies** in units of $L^{-2}$ are $25/96$, and the third is $121/96$. The next meridional square already exceeds the latter. The frequency list is a bounded arithmetic check of the formula.
* The round-mode checks use the exact multiplicities through shell 25, for 65 common shifts and seven choices of component count. At reversed unit shift a zero pair lies **below** the designated slots. For the shell test the cut index is $-2(b-1)$ with $2b$ zeros. These finite lists do not establish a Fredholm index on general data.
* The program tests the determinant under constant diagonal boosts, the Bondi cancellation, and the chirality compression on reference eigenvectors.
* For (C1), exact symmetric elimination compares 1,280 four-by-four forms with their two-by-two Schur complements, including noncommuting blocks and 52 cases with a kernel. The full negative count loses two after removing the negative block, while nullity is unchanged. For (C2) direct substitution brackets the scalar root in 240 cases.
* The two cap integral estimates in (C3) are checked as rational multiples of $\pi$. For $n=12$, the reciprocal of the degree-24 Taylor sum for $\exp(12)$ bounds $\exp(-12)$ from above by $1/160000$. The right side of (C3) is less than $0.000115$. This last bound tests the expression only. The strict energy conclusion for the varying cutoff family is asymptotic and does not specify an onset at $n=12$.

## What remains to be assessed

An external review should check the pairing and exterior sign, the calibrated momentum dipole, and the extent to which the observer and spin data meet the intended physical interpretation. The second rule in (5) has a weaker zero criterion. A mass independent of arbitrary normal boosts, a comparison of directions on unrelated surfaces, monotonicity, and uniqueness under stronger physical axioms are not obtained. The distinction from the explicit propagation equations does not by itself establish historical priority over all of Bergqvist's family.
## Additional checks on the selected observer

1. With $x=-a_{n,t}$, $y=a_{n,t}$ and $Z=0$ on the sequence (C3), $f=0$ minimizes the trace objective because the two coefficients agree pointwise and the two traces never vanish at finite $n$. At the limiting equator the trace data are both zero. The signed values in [the comparison](comparison.md) therefore also test continuity of the trace-reduced signed prescription along this family, even though the boosts that set $B'=2$ diverge.
2. The [observer checks](observer_check.py) bound the effect of the shear on a radiative cut and compare two inputs for the same frame orbit on periodic grids. The [finite pencil](pencil.py) separately tests the need for the Gram correction. The predicted limiting product is $36/25$ and dropping the Gram factor would give 3. The [proof](calibration.md) uses both the gap to the third singular value and the exact operator congruence.
3. In [the determinant comparison](spinors.md) a bound on average energy alone would not lower-bound the mass. The determinant-one change that equalizes the energy matrix is essential. The real orthogonal complement includes the three imaginary quaternion directions after multiplication by $i$ and the scalar one, as well as all higher modes. The test [in one angular variable](verify.py) uses $z=x_3$, weight $1+z$ and the derivative rule $a\mapsto a+(1+z)a'$ for the spin-up column, with its reflected partner. It solves two scalar stationarity problems and checks degrees 0 through 18. These checks do not restrict the proof to symmetric competitors. The sharp difference $17/3120$ multiplies $\eta^2$, or $9\epsilon^2/16$ in the original parameter. The interval of validity of the asymptotic expansion is not numerically certified.
4. The [same program](verify.py) brackets three masses with rational bounds on fourth roots and a quadratic inequality. It checks 400 combinations of periods, derivatives and starting boosts including equal shear norms. The zero-flux decimals are illustrations. The failure is strict by monotonicity in the exact calculation. Using coordinate length in place of proper axial length introduces a factor $e^\psi$ that varies during the test.
5. At a one-sided trace degeneracy a rescaled shear may blow up. Only the continuous reduced operator and its levels enter [the trace-reduced signed rule](selection.md). The additional cap in that file does not establish strict rigidity. No unrestricted spatial alignment through spectral ties is asserted.

The strongest claims most in need of review are the location of the zero modes for the signed spectrum, the four-vector calibration on radiative cuts, and the applicability of the additional physical selection criterion. No formal proof assistant or independent specialist verification is claimed.

For the proposed answer (5), see the [separate verification](scope.md). In particular §4 is dispensable for that flat test. The reversed collar is a counterexample to strict rigidity.
