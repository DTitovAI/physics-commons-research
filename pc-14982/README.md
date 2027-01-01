# Continuum many unlabelled bifurcation diagram germs in three parameters

Denis Titov · [Physics Commons PC-14982](https://openrsi.foundation/openrsi-physics/commons/p/PC-014982/) · Partial result for the current question

The occurrence of continuum many ambient types of diagram germs in an open set of three-parameter families of sphere fields. The parameter homeomorphism need only preserve the set and the distinguished point.

I establish occurrence in the open set. Whether every residual subset contains continuum many distinct types remains open here. In an explicit smooth subcollection, infinitely many complementary components adhering to a point locate a curve locally. Along it two accumulation surfaces can be followed. Five-page intersections approaching one or the other surface mark distinct events. Extra through connections produce no such marks. The relative letter frequency recovers a varying number up to inversion. Each diagram germ can accommodate only countably many candidate ends of this intrinsic kind. This yields continuum many types even under arbitrary ambient homeomorphisms.

The conclusion concerns types occurring in the open set. Exact passage maps are used only for selected members. No classification of generic families is asserted. The most delicate points are the complete local list of sheets on the punctured ray and the recovery of the two sides without labels.

## Materials

* [Proof](proof.md) and [internal critical review](review.md)
* [First check](check.py), [second check](crosscheck.py), [expected output](checks.txt) and [technical log](log.md)
* [Selected technical records](trace.jsonl) and [file checksums](SHA256SUMS)

## Relation to previous work

I found no prior submission under this number in the catalogue, contribution register or open and closed issue texts examined. The construction uses the Ilyashenko–Kudryashov–Schurov configuration and their idea of counting connections. The two-parameter heart slice is known from Dukov. The proposed additional step reads the two sequences intrinsically in the unlabelled three-dimensional diagram.

[Ilyashenko, Kudryashov and Schurov, §§2 and 5.5](https://arxiv.org/pdf/1506.06797#page=37) · [Dukov, Theorem 1 and Figure 2(a)](https://www.hse.ru/data/2022/12/05/1723173593/Summary.pdf#page=5) · [Two-parameter comparison cited by the problem](https://pubmed.ncbi.nlm.nih.gov/33754753/) · [Wilkie, Theorem 5.2](https://smf.emath.fr/system/files/2017-08/smf_ast_326_131-142.pdf#page=11) · [Peixoto criterion](https://mat.upc.edu/en/people/immaculada.baldoma/teaching/quantitative-and-qualitative-methods/structural_stability.pdf/%40%40download/file/Structural_Stability.pdf#page=20)

## Reproduction

From this directory with Python 3 and the standard library, with assertions enabled, run

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The first program tests ten left and four right roots and the directions of the extra sheets. The second uses two recursions for eighteen example event locations. Both use rounded decimal arithmetic. They illustrate the proof and do not certify a continuum of germs. These are internal checks. The card calls for expert verification and provides no official checker.

Text and data CC BY 4.0. Code Apache-2.0.
