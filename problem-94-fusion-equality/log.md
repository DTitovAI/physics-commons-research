# Development log

2026-12-15, UTC. The [technical selection](actions.jsonl) includes source metadata, exploratory code and outputs, manuscript edits, exact circuit construction and test results, with bounded outputs and private paths redacted where present. This is a selection of research operations, not a complete session export.

- 18:55–19:01. Checked the model, reviewed public paper descriptions and built the optical circuit in an exact field. The first official local run reproduced 7/12.
- 19:01–19:03. Grouped ordered triples by ancillary support. Tested the determinant relaxation on unitary families, including candidates from a numerical optimization. It can exceed the target.
- 19:13–19:15. Checked exact arithmetic on both the tritter and a five-mode Fourier circuit, including repeated detections, zero events, the cofactor identity and total mass. The relaxed Fourier score was 7√5/25 with zero true success.
- 19:15–19:30. Completed the equality classification and the rotation estimate for small tails. Rebuilt the circuit and repeated the official local check.
- Publication preparation. Compared the result with D39 and narrowed the emphasis to the structural clauses. The [source note](sources.md) and [proof](proof.md) distinguish the known optimum from the present claims.

Run `python3 -IB replay.py` to check recorded text edits without executing them. Run `python3 -IB build.py` to regenerate the circuit and `python3 -IB check.py` for the independent enumeration. The local benchmark run used its own program, separate from our same-named enumeration script. Its latest verdict is [here](check_output.txt). The earlier drafts in the record precede the publication comparison.
