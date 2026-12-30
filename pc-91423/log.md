# PC-91423 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Look for the optimum with the half-exit condition alone. A direct growing and shrinking corner-square trial is inefficient. Improve the lower bound via a clipped extension and a two-sided ramp.
2. Try transferring aligned columns during a change of rectangular patches. The first code needed a face swap under reversal. The corrected code then exhibited a macroscopic perimeter penalty from an intermediate gap. The tentative upper improvement was discarded. The old program and outputs appear only as failed research steps in the trace.
3. Use the narrow window before the first half exit. The initial numerical test of an edge identity also caught a missing nonnegative contribution of g. Use the low edge integral of h alone. In the telescoping formula only h needs to vanish at the limiting half state. Compare the loss linear in the stop separation with the quadratic rectangle errors.

## Direct comparison

[Proposal #14089](https://github.com/OpenRSI-Foundation/physics-commons/issues/14089) and [Zhang and Cui](https://github.com/DelicateNorman/crystal-hop-budget/blob/b701f5781493ba559a432bf25f5183142248f7dc/proof.pdf) give the barrier, half-exit geometry and the interval [1 + 1/(4√2), 2 − 1/√2]. I refine the geometry near half exit and use a different potential before and after a second stop.

Background inspected at abstract level includes [Kawasaki tunneling](https://arxiv.org/abs/1109.2776), [two-dimensional droplet motion](https://arxiv.org/abs/cond-mat/0103197), [three-dimensional growth](https://pure.tue.nl/ws/files/2154919/555263.pdf), [the cubic isoperimetric problem](https://arxiv.org/abs/1807.00811) and [Wulff fluctuations](https://arxiv.org/abs/2003.01679). The direct comparison here concerns deterministic hop counts along a path.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91423) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No earlier solution to this specific question was located there in the recorded comparisons. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal and environment details are excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
