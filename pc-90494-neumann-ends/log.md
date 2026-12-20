# Development record · PC-90494 · 20 December 2026 UTC

First the transverse tests were calculated with orthogonal axes, including the volume density XY. The longitudinal sine test and a numerical determinant check suggested a strict margin of quadratic order. Allowing distorted sections required retaining the off-diagonal entries of the common metric. The linear tests bound the smallest metric eigenvalue and the determinant controls the trace range.

The original signed-quadrant Bernstein attempt encountered a negative mixed coefficient. Reparameterizing each triangle by ordered absolute slopes resolves this while retaining equality at the origin. An intermediate empty file event reflects a failed edit. The check was recovered from the earlier technical record, revised and tested. A separate fiber argument gives the higher-dimensional extension.

A further audit corrected the trace comparison in §4. The diagonal sum in the trial matrix can exceed the trace excess by a factor up to 5/4. Retaining the two correction terms gives a positive final margin of 43/108 without changing the theorem. The exact check now includes these constants.

[Selected dated technical records](trace.jsonl) include source metadata, intermediate statements, file revisions and checks. Notes carry their recording times. Earlier versions are superseded by [the proof](proof.md) and [the final certificate](check.py). The record is selective and omits some searches, commands, intermediate work and outputs.
