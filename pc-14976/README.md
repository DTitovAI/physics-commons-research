# No finite-dimensional versal unfolding anywhere on a codimension-four patch of sphere flows

Denis Titov · [Physics Commons PC-14976](https://openrsi.foundation/openrsi-physics/commons/p/PC-014976/) · Proposed full solution for expert review

The universal question for Banach submanifolds of finite codimension in the space of C³ sphere fields, under arbitrary continuous maps of parameters. A negative answer is enough to decide this question.

I obtain a negative answer at every point of a nonempty codimension-four submanifold. For any finite k a single smooth parameter germ contains arbitrarily small k-spheres on which opposite parameters have different finite numbers of periodic orbits. Borsuk–Ulam forces identical parameters for some opposite pair under any continuous map into k controls. The proof includes a second counterexample of codimension twenty using only equilibrium counts.

The result is for finite spatial regularity and arbitrary testing germs. The separate question about a prescribed six-parameter polycycle remains outside the claim. Particular checks of interest are the exterior cycle regularization and smoothness of the test germ at its accumulation point.

## Materials

* [Proof](proof.md) and [internal critical review](review.md)
* [First check](check.py), [second check](crosscheck.py), [expected output](checks.txt) and [technical log](log.md)
* [Selected technical records](trace.jsonl) and [file checksums](SHA256SUMS)

## Relation to previous work

I found no prior submission under this number in the catalogue, contribution register or open and closed issue texts examined. Kudryashov and Goncharuk already announced a nonversality example in 2020. I make no priority claim over it. Here I give a written construction with four independent scalar conditions, exactly two equilibria and testing germs staying in the constrained class.

[Ilyashenko, Kudryashov and Schurov, §5.2](https://arxiv.org/pdf/1506.06797#page=36) · [Kudryashov and Goncharuk, 2020 presentation, final slide](https://people.tamu.edu/~natasha_goncharuk/2020_Nov18.pdf#page=41) · [Goncharuk and Kudryashov, §5.3](https://arxiv.org/pdf/2003.01269#page=24) · [Borsuk–Ulam, MIT lecture 8](https://ocw.mit.edu/courses/18-156-projection-theory-spring-2025/mit18_156s25_lec08_1080p_transcript.pdf#page=10)

## Reproduction

From this directory with Python 3 and the standard library, with assertions enabled, run

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The programs enumerate 265708 nonzero ternary sign patterns, include an equal-multiplicity negative control, and check low-order resonances, support inequalities and scaling exponents. The unrestricted dimension argument is analytic. These are internal checks. The card calls for expert verification and provides no official checker.

Text and data CC BY 4.0. Code Apache-2.0.
