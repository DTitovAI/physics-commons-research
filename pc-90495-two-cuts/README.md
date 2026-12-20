# Rigid charge sheets

[Proof](proof.md) · [Comparison and tests](review.md) · [Work record](log.md)

We obtain a universal factor below 1.04138 in the nonreversing model, and the sharp bound one when intermediate charges in the open interval (0.05,0.66) have sublinear count. Both arbitrarily small and large charges may occur together.

With Python 3 and assertions enabled, run from this folder.

~~~sh
python3 -B check.py
python3 -B controls.py
~~~

[check.txt](check.txt) records the full integer cover and the rational reserve test. The convolution portion reuses the coefficients of #4344. [controls.txt](controls.txt) gives two lower-sum diagnostics for insufficient variants of the comparison. Both scripts use only the standard library. The project lists no official checking program for this question.
