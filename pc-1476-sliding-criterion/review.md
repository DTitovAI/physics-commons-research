# Internal review

| Question or attempted failure | Resolution |
|---|---|
| Which order does the group select? | Sections 1–2 and 4 give first-order-of-appearance rules and a test at every cutoff. Section 5 shows why the first-order derivative alone gives more freedom than the order-two Haah theory. |
| Does the rank condition depend on hand-picking invariant operators? | The pairing uses projected coefficients of the input polynomials. Lower layers follow by differentiation for a pure power. For a mixed symbol the rows must be projected together. |
| Could every complex direction be missed by a real test? | The plane Laplacian has only the zero real characteristic. Complex directions supply the actual real and imaginary harmonic shifts. |
| Does a nonzero mixed root suffice? | The seven-polynomial example has a nonzero point, but a quotient of length eight. An independent exact derivative calculation in the [test](check.py) confirms stabilization of polynomial dimensions at seven. |
| Are smooth but nonanalytic solutions lost? | The finite case uses vanishing derivatives or a finite first-order system. Neither assumes analyticity. The infinite case constructs independent functions explicitly. |
| Does the prevalence count cover forced lattice symmetries? | Section 3 gives exact codimension for unrestricted layers, with a minors test on restricted families. A lattice ensemble is not assumed random. |
| Did integration by parts change the answer? | Section 6 tests the action itself. The full Hessian example separates the two conventions. There is no inference of a finite global charge without boundary data. |

The common-zero principle was already suggested by the card, and the constant-coefficient PDE criterion is prior work. The group tests, dimension thresholds, sharp stopping degree and examples are presented for review. This is an internal check only.

## Revision check

A conditional criterion for strict invariance of specified derivative readings. The polynomial space and the chosen cutoff are inputs. The choice of a physical leading action remains open. The group alone is not used to select the derivative orders. No assertion about global conserved integrals without boundary data is made.
