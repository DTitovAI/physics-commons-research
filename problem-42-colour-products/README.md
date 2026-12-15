# Six-gluon colour contraction with sharp product counts

This is a partial theoretical answer to Problem 42. It concerns contraction once colour-ordered amplitudes are available. All coefficients are real constants.

* For interferences of orderings without common adjacent pairs, exactly 30 of the possible 90 interferences are needed, together with all 60 planar norms. There are six sparsest formulas. Each uses a perfect matching. In a corresponding model with weighted squares, exactly 60 squares are necessary.
* For products of arbitrary real linear forms on the 24 fixed-end amplitudes, 24 products are necessary and sufficient for the full sum and 14 for the finite-colour correction. A product here includes a helicity sum.
* The helicity-summed physical functions span all 300 symmetric coordinates. A nonzero minor rules out a loophole from kinematic identities.

The [proof](proof.md) gives all models, normalizations and reductions. The sparse identity works separately for each helicity. The lower bounds apply to the summed functions. These counts leave open the minimum number of scalar operations starting from external momenta.

## Reproduction

Run from this directory with Python 3.12 and assertions enabled. The main verification uses only the standard library.

~~~sh
python3 -B checkrank.py
python3 -B colour.py
python3 -B colour.py --show
python3 -IB replay.py
~~~

The first script checks determinant residue 404710 modulo 1000003. The second verifies the colour contraction, the 145-dimensional channel map and the two inertia counts. The display option prints all 14 product factors for the correction and one 30-pair list. To run the optional six-point comparison, put the authorized Problem 42 reference.py on the Python import path and run compare.py. It tests all six matchings against the independent Berends–Giele evaluation on four finite-field points. The licensed reference code is not included.

## Five-point executable control

~~~sh
python3 -IB five.py > regenerated.slp
cmp submission/n5.slp regenerated.slp
python3 -B symbolic5.py
python3 -IB CHECKER_PATH/check.py submission
~~~

The optional symbolic test uses SymPy 1.14.0. Replace CHECKER_PATH with the authorized directory. The [program](submission/n5.slp) takes 92 operations. [Local checker output](check_output.txt) gives L0 and 14.3344 points with built-in records. There is no six-point SLP in this package. The checker cannot certify the six-point theorem and this five-point control is not a community record.

[References and comparison](sources.md) · [Log](log.md) · [Selected technical actions](actions.jsonl)
