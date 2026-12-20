# Local weak ETH for an impurity coupled to free bosons

Denis Titov · Independent researcher · [PC-15141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15141)

A sufficient-condition theorem for typical eigenstates and a same-class counterexample to strong ETH. The positive theorem includes additional assumptions on frequencies and form factors. The exceptional sequence permits arbitrarily small positive individual couplings.

Read [the argument](proof.md) and [scope, sources and attempted falsifications](review.md). [Work log](log.md) and [selected technical record](trace.jsonl) describe the process. The record contains earlier drafts and deliberate negative tests. The files in this directory are the final versions.

## Reproduce

From this directory, run `python3 -B check.py` with Python 3.9 or newer, no extra packages and assertions enabled. Compare with [the saved run](checks.txt). Verify the files with `shasum -a 256 -c SHA256SUMS`.

The script checks signed thermal pairings from oscillator number paths, the central Fourier scaling on four grids, and the population of an active exceptional eigenstate of a two-mode model at two finite cutoffs. The cutoff illustration is separate from the untruncated proof. The checks are internal diagnostics. The mathematical argument requires expert review.
