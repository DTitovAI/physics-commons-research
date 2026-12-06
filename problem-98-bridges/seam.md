# What happens when two fragments share 17 spins

This section concerns a finite test for a particular way of building a proof at $g=63/100$, $h=9/100$. A negative direction in a local term is compatible with a nonnegative sum on the physical lattice. None of the negative directions here is a counterexample to the dimer conjecture.

## The family being tested

Start with the following ordered list of six [previous templates](../problem-98-correlations/barrier.py).

1. [The unrestricted fragment](../problem-98-overlap/unrestricted.json)
2. [The energy fragment](../problem-98-overlap/target-energy.json)
3. [The vertical-star submission's bulk fragment](../problem-98-vertical-star/bulk.json)
4. [The correlation submission's bulk fragment](../problem-98-correlations/bulk/bulk.json)
5. [Its energy fragment](../problem-98-correlations/energy/bulk.json)
6. [Its damped fragment](../problem-98-correlations/nine/bulk.json), with the original directed triangles restored

For the extended test append 7. [the new unrestricted fragment](bulk/bulk.json) and 8. [the new vertical-square fragment](walls/bulk.json). In every case use the stored redistribution coefficients, restore the physical planar exchange to exactly $63/100$, and omit all scalar lifts, triplet lifts and face penalties. Thus each individual template still sums to $K$ after symmetry averaging and translation. [Restoration of the physical parameters](../problem-98-correlations/barrier.py) · [Pauli calculation](../problem-98-correlations/projection.py)

Reflect each fragment in $U(x,y,z)=(1-y,1-x,z)$. The original and its reflected copy overlap in 17 spins. Their union consists of 11 complete dimers and one additional spin. Index the complete pairs by lexicographic order of their sorted physical endpoints, starting at zero. The lower layer has indices $1,2,3,6,8,9,10$ and the upper layer $0,4,5,7$. The two groups of complete dimers missing from one or the other original half are $A=\{0,10\}$ and $B=\{2,7\}$. Reflection interchanges these sets.

Take any real affine combination of the original and reflected terms, with all coefficients summing to one. Add any of the following zero-sum corrections with arbitrary real coefficients.

* **Occupation terms.** For a subset $S$ of the 11 dimers put $Q_S=\prod_{i\in S}Q_i$. Allow every $S$ meeting both $A$ and $B$. Within each lattice-symmetry and even-translation class the coefficients must sum to zero. There are 1152 such subsets in 622 classes, hence 530 independent coefficient differences. This includes differences of all degrees from two through eleven whenever their orbit permits one.
* **Spin terms.** The precise 51 signed differences tested are specified below. No independence of the 51 is required.

## An exact obstruction for the six earlier templates

No member of this family using the first six templates and their reflections can be positive semidefinite. A [60-vector certificate](fourth-signed.json.gz) supplies rational weights on local unit vectors, each averaged with its mirror image. One group freezes all upper dimers in singlets, and the other freezes all lower dimers in singlets. In both groups keep the free spin and use total magnetization $+1/2$, omitting the all-singlet dimer row. The dimensions are 6434 and 125.

The verifier checks that the weights are positive and sum to one. It reconstructs the physical matrices, evaluates each quadratic form in integer arithmetic, and divides by the exact squared norm. The ensemble gives the same strictly negative expectation to every one of the twelve input terms, approximately $-0.00001332264695$. Within each of the 622 classes all occupation expectations coincide. Every spin correction has zero expectation. The affine constraint then preserves the strict negative value. This also excludes adding any terms whose compressions vanish on both tested subspaces.

## A combination that passes three tests and fails a fourth

Adding the two new templates changes the picture. Average each of the eight with its reflection and use the [following numerators](combination.json) over 100000, without any additional corrections.

$$
(-39677,-5019,74130,-213792,-11131,-31982,261116,66355).
$$

Their sum is 100000. The resulting matrix is strictly positive on the nonvacuum magnetization coordinates in each of the first two tests above, as well as in a mixed test retaining dimers $1,2,3,4,5,6,7,9$. It fails on the mixed test retaining $1,2,3,4,5,6,7,8$. Both mixed tests have dimension 24309. All dimers not retained are frozen in singlets. A [specific integer vector](opposite.json.gz) gives normalized expectation approximately $-0.00995525$ in the fourth test. The third test admits the vertical square $\{3,4,5,6\}$. The fourth also admits $\{7,8,3,4\}$. This is a reason to keep both tests in a future search.

For the three positive checks the exact rational input is $M/q$. To control integer ranges, form $C=\lfloor M/10^6\rfloor-rI$ by entrywise rounding, where $r$ is the maximum number of nonzeros in a row. Check diagonal dominance of $M-10^6 C$ directly and use the integer Gram test on $C$. [Block report](compression.json) · [Full replay and negative-vector check](compression.py)

Positivity on three separate compressions does not imply positivity on their linear span or on the entire 23-spin patch. The failed fourth test concerns this particular combination.

## Obstructions for all eight templates

Combining the lower, upper and fourth compressions, we obtain three exact certificates for nested families. Each uses the sixteen input terms and all 530 occupation differences. The signed differences are taken in the order of the groups below.

* With no spin differences, a [14-vector mixture](eight-occupations.json.gz) has common expectation approximately $-9.04395\cdot10^{-5}$.
* Including the first 24 differences, a [38-vector mixture](eight-spin-24.json.gz) gives approximately $-1.76205\cdot10^{-6}$.
* Including the first 33 differences, a [46-vector mixture](eight-spin-33.json.gz) gives approximately $-2.39286\cdot10^{-7}$.

For each mixture the verifier checks positivity and normalization of the weights, exact equality of all template expectations to the same negative rational, equality of the occupation moments in every class and zero expectation for every stated signed correction. In the fourth compression both dimers 0 and 10 are absent, so any occupation monomial touching both arms vanishes, also after reflection. The verifier contracts each spin operator explicitly. [Exact rational values and counts](seam-check.json)

These tests rule out positivity for any choice of real affine coefficients in the specified families. The eight-template result with 33 corrections leaves the final 18 corrections unrestricted by this obstruction. The six-template result with 51 corrections does not extend automatically when templates are added.

## The 51 signed terms

Write $J(X,Y)=(XY+YX)/2$. On an ordered pair of dimers $(i,j)$ the [five basic scalar operators](spin_seam.py) are, in order,

1. $T_i\cdot T_j$,
2. its square,
3. the spin-difference dot product $\Delta_i\cdot\Delta_j$ in Jordan product with the one-triplet projector $(Q_i-Q_j)^2$,
4. $T_i\cdot\Delta_j/2$,
5. $T_j\cdot\Delta_i/2$,

where $\Delta_i$ is the first physical spin of the sorted pair minus the second. In each term below average the specified expression with its mirror image. Form the lower expression minus its upper partner, except for the two signs explicitly indicated.

* Use the first four entries on endpoints $(2,10)$ below and $(0,7)$ above. Multiply them by the spectator projectors on the remaining marked indices in the six pairs of lists [here](seam.py) and [here](enhanced_seam.py). This gives 24 terms.
* On $(a,b,c)=(2,6,10)$ below and $(0,4,7)$ above, let $L_j$ and $R_j$ be the five entries on $(b,a)$ and $(b,c)$ in one-based indexing. Use $Q_aR_j$ for all five entries and $J(L_4,R_4)$, $J(L_4,R_1)$, $J(L_1,R_1)$, $J(L_5,R_5)$. These are [nine more expressions](central.py).
* Multiply each of the nine by a fourth projector on dimer 3 or 9 below, paired with dimer 5 above. In the case of dimer 3 the third and fifth expressions require addition of the upper partner. The two signs follow from the actual orientation of the ordered spin differences. This gives [18 more terms](through.py).

[The verifier](check_seam.py) expands every signed pair into Pauli words and checks cancellation under the full physical sum. [Occupation verification](seam_proof.py) enumerates every subset meeting the two sets and compares rational probabilities. The search used floating optimization and exact row reduction. The verification of the final mixtures uses neither the optimization result nor any bound on the affine coefficients.

## Commands

Run from this directory in the environment specified in the [main note](README.md). No binary search cache is required.

```sh
s=$(mktemp -d)
python -B check_seam.py "$s/seam-check.json"
VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python -B compression.py "$s"
```

The first command checks the obstructions, including all orbit and spin identities. The second verifies the three positive compressions, compares their matrix hashes with the archive and tests the exact negative expectation on the fourth projection. Each uses the full physical basis of the stated test, with frozen dimers contracted analytically.
