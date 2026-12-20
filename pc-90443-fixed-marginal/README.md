# PC-90443 · Two-way channel simulation

Denis Titov · Independent researcher

[Proof](proof.md) · [Prior work and independent checks of the steps](review.md) · [Development notes](log.md) · [Selected technical record](trace.jsonl)

For arbitrary finite-dimensional bipartite channels, two fixed-marginal extension costs characterize exact simulation after regularization. The regularized ordinary NS max divergence can be strictly smaller. Vanishing-error simulation matches both regularized expressions asked about in [PC-90443](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90443). The Umegaki part uses the family theorem of Gao, Ji and Liu. The one-use substitutions tested in the proof fail. Other possible single-letter formulas remain open. Submitted as partial for this reason.

Use Python 3.9 or later with assertions enabled. From this folder run

~~~sh
python3 -B check.py
~~~

[Recorded output](checks.txt). Only the standard library is required. Tests use exact rationals and cover finite instances. The source for the asymptotic conclusions is the written proof. This problem has no official checking program. The submission requests independent mathematical review.
