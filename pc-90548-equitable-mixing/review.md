# Internal review and comparison

## Prior results

The exact [proposal #3859](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859) concerns nonnegative rank on connected unweighted simple graphs of simple spectrum. We use the squared spectral factorization of [Coutinho and Guo, §4.1](https://arxiv.org/abs/2404.02236) and distinguish it from the ordinary-rank drop for regular graphs in [Coutinho, Godsil, Guo and Zhan, Lemma 5.1](https://arxiv.org/abs/1709.03591). See also [Godsil](https://arxiv.org/abs/1103.2578) for general average mixing and [Godsil, Guo and Sobchuk](https://arxiv.org/abs/1910.02039) for diagonal entries.

[Qian and Yu, #4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) give the two-center sufficient condition, exact rational tools and enumeration through nine. [#5408](https://github.com/OpenRSI-Foundation/physics-commons/issues/5408) reports enumeration through ten and gives structural tests including spanning-tree transport, repeated columns, cospectral vertices and a weighted inscribed cone. The catalog comparison at preparation time listed #4714. We also used the public [#5408 proof](https://github.com/QingyunQian/OpenProblemHunter/blob/1e5dc7f284cafbe1fe569db1e6a5426db903187a/problems/PC-090548-order10-and-obstructions/proof.md) for comparison regardless of listing. We did not repeat those enumerations.

Here a nonnegative combination of columns in the orthogonal complement supplies directions for a quotient cone. The bound saves one label per disjoint regular module irrespective of graph size. The infinite family rules out several simpler explanations for that saving. It does not claim to exhaust all transport certificates. We found no matching quotient calculation or module theorem in the sources checked.

## Checks of the most vulnerable steps

* A rank drop over the reals gives no automatic nonnegative compression. Equation (2) explicitly supplies both nonnegative factors. A single nonsingleton module suffices. No nonnegativity of eigenvectors is presumed before squaring their entries.
* Quotient coordinates are normalized by square roots of cell sizes before squaring. In the degree test the subtracted diagonal is that of the square of the quotient. For the example it is 26 and 41 even though the internal degrees are 1 and 4. Without the residual weighting the two-cell scalar test fails in both directions. Equal-sized cells do not suffice on their own.
* A long appended path can create spectral collisions. The periodicity proof restricts its length to an unbounded subsequence. It uses consecutive leading characteristic polynomials, a reversible recurrence and invertibility modulo the old nonconstant polynomial. It does not require a field structure on that quotient ring. The cosine obstruction uses just two normalized rows. It therefore allows arbitrary choices of the vector in the weighted cone test.
* Both vertex-deleted and spectral-column tests were run. Distinguishing vertices alone would leave a possible degeneracy among squared eigenvectors. As a control the two characteristic polynomials also agreed with direct determinant evaluation modulo 1013 at integers from zero up to the order inclusive. For the 16-vertex example a second test tried all 65,518 proper nonsingleton subsets and found no module, agreeing with pair closure.

These checks were internal. The code establishes the examples. No enumeration at a new order, project verdict or complete answer is claimed.
