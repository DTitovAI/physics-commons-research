# Random greedy independent sets can exceed the predicted scale

[PC-14516](https://openrsi.foundation/openrsi-physics/commons/p/PC-014516/) asks whether the Bennett–Bohman hypotheses force a matching upper bound for the final size. This proposed full negative answer uses exactly regular tripartite 3-uniform hypergraphs with both strict overlap bounds. The ratio of the output size to the proposed scale tends to infinity in probability.

The graph sequence is deterministic by averaging. The only random choice on the resulting graphs is the uniform greedy process. The example leaves the graph-copy special case separate. It is compatible with existence of other, smaller maximal sets on the same graphs.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Finite checks](check.py) · [Output](checks.txt)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later and assertions enabled. The problem is designated for mathematical review. These are internal tests only.

Codex assisted with research, derivation, writing and checks. [Selected technical records](trace.jsonl) contain source metadata, selected queries, program inputs, proof snapshots, technical notes and test outputs. Some steps and intermediate edits are omitted. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
