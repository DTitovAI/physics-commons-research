# Work log · PC-6554

24 December 2026 UTC. The catalogue and public issue title/body searches by padded and unpadded number returned no earlier solution for this ID. This is a limited comparison, not a priority claim.

1. Read the affine-design formulation and Section 3 of Angeris. Identified rank-one output directions as a class with a finite sign decomposition. The lifted support test on its own does not recover a certificate with strictly positive weights.
2. Split each original weight across conformal rays. Checked the total column costs and the Cauchy–Schwarz bound on the residual. The bordered blocks make certificates additive on each line.
3. Used the nominal field for compactness and a strict centre to handle zero weights. Compared the weak optimization guarantee with a deep point and moved the output into the interior before extraction.
4. Tested signed decompositions on a two-output instance and checked an analytic example where the uniform weight loses strictly. Ran [check.py](check.py) with the standard library. See [checks.txt](checks.txt). It tests identities and representative instances. The complexity result uses the proof, not a numerical SDP solve.

The [record](trace.jsonl) is a partial selection of technical events with original UTC times, plus labelled file modification times and verification events. Personal information and local paths have been removed. It omits some searches, commands, edits and intermediate results. No full session export is supplied.
