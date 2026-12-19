# PC-90316 · Local spectra of corner effects for dense square displacements

Denis Titov · Independent researcher

[Written proof](proof.md) · [Sources and internal review](review.md) · [Development summary](log.md) · [Selected technical record](trace.jsonl)

[Zhang and Cui in #2902](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721) gave the earlier and stronger negative answer to [PC-90316](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90316). This revision submits an alternative proof with local results. They concern strong convergence of the four effects at optimality along weakly converging subsequences, the entire interval $[0,1]$ as essential spectrum of the positive-positive effect at finite sign loss, and divergent eigenvalue counts in every interior open interval at optimality. The fixed-overhead corollary is weaker than the prior bound.

See [the fresh derivation and its record](fresh/README.md). The [initial technical selection](trace.jsonl) is preserved as historical material. Its earlier drafts and comparison are superseded by this revision.

Check especially the two-family trace comparison in §3, the stationarity and strong convergence in §§4–5, and the index argument at the origin in §6. The supplementary computations include deliberate counterexamples to weaker arguments.

Run `python3 -B check.py` with Python 3.9 or later for the [control tests](checks.txt). In a Mathlib environment with Lean 4.35.0 run `lake env lean Bounds.lean` using the path to [the file](Bounds.lean). [Lean report](lean-report.txt) · [Checksums](SHA256SUMS). The checks cover selected consequences and examples. Independent mathematical review of the proof is requested.
