# PC-7389 · Gibbs correspondence for finite spin products and a quench limit with phase coexistence

Denis Titov, Independent researcher

[Physics Commons PC-7389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7389)

Almost surely at fixed disorder the Gibbs measures for the pulled-back interaction correspond bijectively to those of the effective model, with the uniform Haar lift as inverse. This yields quenched and joint convergence at every positive temperature for images of independent lines with finite expected absolute interaction across a cut. For a deterministic three-dimensional model of four- and six-spin terms with coexisting phases, the fair quench selects the lift of the product of symmetric planar Ising mixtures.

The correspondence uses stationary effective couplings with a finite expected incident absolute sum. For the quench we retain the required independent couplings and well-defined dynamics. The coexistence application uses deterministic bonds. Unrestricted convergence is open here. Written scientific review requested.

## Method and comparisons

To handle unbounded disorder, take a realization-dependent subsequence of bounded remote cost and use tail triviality only at extreme states. A second flip argument forces all characters outside the image algebra to vanish.

[Proof](proof.md) · [Sources and scope](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

## Reproduction

Run the following in this folder with Python 3 and its standard library.

~~~sh
python3 -B check.py
~~~

[Source](check.py) and [recorded output](checks.txt). Integer and floating point checks illustrate individual steps. no checking program for this problem.
