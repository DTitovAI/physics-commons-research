# PC-90342 · A qutrit threshold with a distinct loss outcome

Denis Titov · Independent researcher · Partial result

For every finite qutrit POVM, the Haar parent attains efficiency $3(1-p)^2$ for $1/2<p<1$. This is the projective upper bound. The argument uses a time-dependent cutoff on pair planes and a cancellation of the frame-dependent moment. It also applies blockwise in any dimension when each block has size at most three.

* [Proof](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90342) · [Sources, attribution and internal review](review.md)
* [Exact checks](check.py) · [Output](checks.txt) · [Development notes](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Run `python3 -I -B check.py` in this directory with assertions enabled. The Python 3 standard library suffices. The script verifies the polynomial certificate, scalar identities and a seven-label frame. No official checking program applies. Please review the analytic argument and priority independently. OpenAI Codex assisted in the derivation, checks and writing.
