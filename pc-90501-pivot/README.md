# Reproduction for ideal Type-I fusion

[Proof](proof.md) · [Comparison and internal review](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl)

Use Python 3.12 with the standard library. No external package is needed for replay.

~~~sh
python3 -I -B check.py
python3 -I -B policy.py
python3 -I -B policy.py --json > policy.json
shasum -a 256 policy.json
~~~

The expected summaries are [check.txt](check.txt) and [policy.txt](policy.txt). The exact JSON transition graph is generated deterministically from [policy.py](policy.py). Use the [proposal verifier at the pinned revision](https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/c8144ee65c1139a935f9094735dfe24e880fe3fe/proposals/minimum-photon-overhead-type-i-fusion-2d-cluster-states/verify.py) as verify.py after inspection. Its SHA256 is bd8c8cb154c89a6e96e2077af3762707d121ce2bf1eefee9815d64eba2a3f7cc.

~~~sh
python3 -I -B verify.py --check-json policy.json --target grid4x4
~~~

The returned exact photon and fusion means are 140056199168/40516875 and 49146518966/40516875. Peak live count is 66. The 332 states describe only the fixed-reserve example. The compiler runs the recipe on representative outcome histories, records graphs and operations, moves initial deletions into incoming branch maps, and merges states by iterative refinement of successor classes. Even a mistaken identification would still have to pass the external transition and expectation checks.

The stronger flexible policy is specified by the transition rules in Sections 5–6. Its two balance systems, graph motifs and rational row calculation are checked in [check.py](check.py). No complete JSON expansion of that policy or of the very large precision-indexed sequence is claimed.

Verify the distributed files with `shasum -a 256 -c SHA256SUMS`. Earlier technical drafts in the trace are superseded by the files in this directory.
