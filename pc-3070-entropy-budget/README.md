# PC-3070 · Sharp entropy cost of approaching both static quadratic transport formulas

Denis Titov, Independent researcher

[Physics Commons PC-3070](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3070)

For either cost in #1048, let $x$ be a tolerance on its excess over $W_2^2$ divided by the squared minimum edge length. The minimum entropy production in the infimal sense is $H\log(1/x)+O(1)$ as $x\downarrow0$, where $H$ is the least expected hop count among quadratic-optimal routings. With absolute log flux ratios bounded by $L$, the best normalized excess is $\Theta(e^{-L})$ as $L\to\infty$.

The lower bound allows arbitrary deterministic Markov rates in the stated regularity class. The recovery rates satisfy instantaneous detailed balance and exact endpoint constraints. The common force cap concerns one-way probability fluxes. No exact finite-budget optimizer is claimed. Written scientific review requested.

## Method and comparisons

The earlier endpoint correction could cost too much in the integrated mobility envelope. After reading both the original proof and its review, the revised construction uses two scaled passes of one hop-minimizing plan, a common principal force on all edges and an exact discrete summation by parts. The known schedule and harmonic side-current calculation are credited in the proof.

[Proof](proof.md) · [Sources and scope](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

## Reproduction

Run the following in this folder with Python 3 and its standard library.

~~~sh
python3 -B check.py
~~~

[Source](check.py) and [recorded output](checks.txt). Integer and floating point checks illustrate individual steps. No official checker for this resource refinement. The registered Lean target is a separate negative flux-law theorem. No official pass is claimed.
