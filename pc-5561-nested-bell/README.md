# PC-5561 · Nested GYNI facets

Proposed full negative answer to [PC-5561](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5561), submitted for independent review. A five-party binary Bell facet has local and quantum maximum 1 and has nonsignaling examples with values 4/3 and −1/3. No single-copy local orthogonality clique represents the facet. The construction extends to every odd number of parties from five on.

1. [Proof and concrete table](proof.md) and [sources and adversarial checks](review.md).
2. Run `python3 -I check.py` using Python 3.9 or later with assertions enabled. The standard library suffices. Compare [checks.txt](checks.txt).
3. In a Lean 4.35.0 Mathlib environment run `lake env lean Bounds.lean` on [Bounds.lean](Bounds.lean). The [report](lean-report.txt) concerns four auxiliary lemmas only.
4. Verify the other nine files using `shasum -a 256 -c SHA256SUMS`. See the [work log](log.md) and [selected technical record](trace.jsonl).

OpenAI Codex assisted with research, search, derivation, drafting, implementation and internal checking. No independent assessment is implied.
