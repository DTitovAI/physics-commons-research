# Technical work log · 2027-01-01 UTC

* Read the fixed single-budget condition. Compared #2089 and #2389 and their sources. Adopted the existing three-colour layout and ring reduction.
* Derived the unequal-child formula by conditioning on the central spin. The first floating-point search in complete-node trees with empty terminals suggested a 52-site first pass. Adding star and bare-ring caps reduced this to 44, with children costing 11, 12, 13. The 43-site comparison was too close to decide by rounded temperature estimates alone.
* Constructed the full graph with rational coordinates. The benchmark's unmodified verifier/check.py returned target_met. Added the 18-spin Qian cap and unrestricted central ring chains to the exclusion proof. The lower-bound recurrence at 4.48496 gives a negative gap below −0.000099 for at most 43 sites. The 44-site example is positive at 4.48497.
* To handle very uneven trees, transformed the error by a concave rational function before applying the ternary leaf identity. Bracketed the exponent between 1.345 and 1.347. A separate direct spin sum agreed on 72 tests.
* Replayed construct.py, finite.py and the pinned evaluator in a clean copy. The graph and the three saved outputs reproduced byte for byte. See [reproduction commands](README.md) and [technical events](trace.jsonl).

The technical selection includes dated research notes, design experiments, verification inputs and outputs, drafts and evaluator summaries. Earlier exploratory files in the selection can differ from the final files. It is a partial record, not a full session export. No external specialist verification is claimed.
