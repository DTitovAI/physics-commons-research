# Positive entropy with uniformly bounded lifts

Use the charts, symmetries and inequalities (1)–(2) of [the proof](proof.md). Throughout, distances on the torus are quotient distances. We first give a separation argument, then count words. No equality between the entropy of a marked code and that of the flow is assumed.

## Separation despite variable flight times

Two distinct next letters at a common base mark require disjoint closed intervals in its first coordinate, by the backward bounds in the certificate. The three subsets of the chart using the **closed** versions of those intervals remain disjoint even if one is flowed by an arbitrary time of magnitude at most $0.02$. Indeed all these short arcs remain in the cube of radius $0.1$ radians about the center. The normal velocity has constant strict sign there, so the base plane cannot be hit a second time. This cube is embedded in the torus. Compactness gives a positive minimum separation uniform over all three pairs, and the symmetries are isometries. For orbits with the same starting chart and a common word prefix, (2) bounds the difference of their arrival times by $0.02$. Thus at the earlier arrival they are separated on the torus by at least that minimum. This also gives separation at some integer time up to that arrival, with a possibly smaller but still positive constant, by uniform continuity of the flow for times in $[0,1]$.

## A finite alphabet of bounded excursions

Give the letters $L,A,B$ time costs $15.829,143,227$. For $s=0.0134$ we have
$$
 Z=\sum_{a=L,A,B} e^{-s\,\mathrm{cost}(a)}>1 .
$$
The [rational test](audit.py) uses lower Taylor polynomials. For words of length $n$, the sum of $e^{-s\,\mathrm{cost}}$ is $Z^n$. Sort by the three letter counts, terminal linear part and translation. There are polynomially many classes since translations have entries in $\frac14\mathbb Z$ of size $O(n)$ and the linear group is finite. Thus some class of size $M_n$ and common cost $t_n$ satisfies
$$
 M_n e^{-s t_n}\ge Z^n/\operatorname{poly}(n).
$$
Append the same bounded-length correction to every word in the class to make the linear part the identity. This is possible since the linear generators belong to a finite group, so their inverses are positive powers. Each corrected word has the same translation $w$. The corrected words have common length and cost at most $t_n+C$ for a fixed $C$.

The eight orientations in the circuit $W=ABBBABBB$ are the entire group of determinant-one signed permutations whose permutations fix the third axis as a set. There are eight such matrices and the eight images of $(1,1,1)$ are distinct. Their matrix sum is zero, as seen by summing the four sign choices of each permutation. Insert any corrected word before each of the eight letters. The total extra displacement is zero since the inserted translations are precisely the eight rotated copies of $w$. The bare circuit contributes $(0,-13,0)$. Do the same on the cyclically shifted circuit $BBABBBAB$ whose translation is $(0,13,0)$ and which traverses all eight orientations. Concatenation now gives the **identity affine map of the lift**. We have $M_n^{16}$ distinct equal-length blocks, each of cost at most $D_n=16(t_n+C)+3296$.

Concatenate these blocks bi-infinitely. For fixed $n$ every orbit returns at block boundaries to the same lifted base square. All remain in one bounded box because the speed and the time per block are bounded. Take the closure of the union of all their flow lines. This is a compact invariant set in the lift. Among the first $m$ blocks one has $M_n^{16m}$ choices, with arbitrary fixed extensions. Any two different choices separate on the torus by time $mD_n$ by the first differing letter argument. They also separate in the lift. The time-one entropy on either compact set is at least $16\log M_n/D_n$, strictly larger than $0.0134$ once $n$ is sufficiently large, because $n\log Z$ dominates the logarithmic counting loss and the fixed overhead.

This produces one bounded invariant set for a sufficiently large fixed $n$. It gives no lower bound on its Lebesgue measure and no estimate of the entropy of the physical volume measure.
