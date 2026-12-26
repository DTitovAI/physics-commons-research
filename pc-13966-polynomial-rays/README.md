# PC-13966 · All integer multiples from a fixed list of paths

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013966/) · [Proof](proof.md) · [Internal review](review.md) · [Reproduction](check.py) · [Results](checks.txt) · [Work log](log.md)

For a fixed noninteger chromatic root, a single graph template gives every integer multiple from two onwards. The numbers of markers of the different types are fixed polynomials with integer coefficients in the multiplier. Deleting the core clique leaves a subdivided star. The degrees and list can depend on the initial root. Section 7 gives explicit counts for the root $1+i$ of the five-cycle.

The multiplicative closure question already has an affirmative answer. The additional assertion is simultaneous polynomial control over the whole family. The case of multiplier one uses the original graph.

Run `python3 -I -B check.py` here using Python 3. The program checks exact identities, a finite correction example and a mixed real and complex example. It does not construct templates for arbitrary inputs. The general existence argument is analytic and algebraic. The card specifies expert verification.
