# Can an information current improve the best achievable power?

Denis Titov · Independent researcher · [PC-10387](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10387)

**Proposed solution for finite stationary bipartite Markov networks.** The answer depends on the admissible kinetic design. Equations (1)–(4) give a routing and holding-time criterion and a finite certificate for compact rate sets. The certificate is guaranteed to exist in cases of strict advantage. It does not bound the search time or supply a two-sided algorithm for arbitrary constraints.

For adjustable interactions and barriers under total escape caps, a compatible-cycle test characterizes advantage, including ties and unattained suprema. Equal caps preclude it. General caps give a ratio strictly below two, with sharp supremum two. With shared rates across equivalent branches, even equal caps can give an arbitrarily large ratio over a sequence of networks.

## Reproduction

1. Read [the written proof](proof.md). The comparison is at fixed work increments, within one admissible set at a time. The general scope and attempted counterexamples are in [review.md](review.md).
2. Run `python3 -I check.py` in this directory with Python 3.9 or later. Only the standard library is used. Compare [the output](checks.txt). This includes exact rational stationarity tests and floating-point diagnostics. The mathematical argument does not rely on numerical optimization.
3. In a Lean 4.35.0 environment with Mathlib run `lake env lean Bounds.lean`. See [auxiliary identities](Bounds.lean) and [local report](lean-report.txt). The formal coverage is limited to algebraic steps. This card requests expert review and supplies no automatic verifier.

[Technical log](log.md) · [Selected technical actions](trace.jsonl) · [Checksums](SHA256SUMS)
