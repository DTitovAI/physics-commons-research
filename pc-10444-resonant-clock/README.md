# PC-10444 · A weak resonant clock can suppress surface detection for every fixed input in a ball

Denis Titov, Independent researcher

[Physics Commons PC-10444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10444)

In the three-dimensional unit ball take odd $n$, $\delta_n=8/(a\pi n^2)$ with $a=\hbar/(2m)$, and $n\epsilon_n\to0$. For every fixed normalized input, the no-click evolution approaches free Neumann evolution and click probability tends to zero through horizons with $(1+T_n)\sqrt{n\epsilon_n}\to0$. This includes $\epsilon_n=c\delta_n^p$ with $1/2<p<1$ on bounded windows, despite vanishing pulse angle and positive ordered-limit loss for a fixed test input.

This is a resonant sequence, without a claim for every step on a power-law curve, every domain or an infinite recording time at fixed parameters. The sequential result of #3058 stands. Written scientific review requested.

## Method and comparisons

The Neumann roots admit centers with phases that are integer multiples of a full turn. The per-step defect of the comparison vector is proportional to the clock step times its correction norm. Layer cancellation is imposed exactly before comparing with the fixed input.

[Proof](proof.md) · [Sources and scope](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

## Reproduction

Run the following in this folder with Python 3 and its standard library.

~~~sh
python3 -B check.py
~~~

[Source](check.py) and [recorded output](checks.txt). Integer and floating point checks illustrate individual steps. no checking program for this problem.
