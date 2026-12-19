# PC-90349 · A limiting law for ripple under bounded current trim

Denis Titov · Independent researcher

Proposed full written solution for independent review. Start with [the theorem, variational formula and passage to the field](proof.md). The other proof files are [strict decrease](variational.md), [the filtered current estimates](currents.md), [construction](sufficiency.md) and [obstruction](necessity.md). This is a limiting characterization, without a numerical optimization of the endpoint.

Read the [scope and prior work](review.md) before interpreting the result. To reproduce the finite diagnostics, run `python3 -B check.py` in this directory with NumPy installed. The [recorded output](checks.txt) is from Python 3.12.14 with NumPy 2.3.5. These diagnostics concern selected identities. No official checking program or independent verdict is claimed.

[Development log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS)

OpenAI Codex assisted with derivation, literature checks, implementation and drafting. The event selection includes UTC timestamps, retrieval metadata, development checkpoints, proof drafts and test executions. Some searches and intermediate changes are omitted. Some file events contain only metadata. Current files supersede earlier versions in the record.
