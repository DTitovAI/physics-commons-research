# PC-91495 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

1. Start from the filtered identities of Zhang and Cui. Retain the term in the filtered energy and solve for the ceiling to one more order.
2. Compare the outer pulse and the inner valley at an intermediate intensity. Keep the angular kinetic contribution in the coefficient of the growing mode.
3. Count full intervals in a polynomial window at the memory minimum. Bound the incomplete ends without assuming one pulse per period.
4. Start at zero modified radial energy at a peak. Match the two adjacent minima by three continuous residuals. Verify that the endpoint intensities must then be equal.
5. Cross-check the energy equations, the two valley normalizations and the two-sided initial shooting choice at different Taylor orders.

## Direct comparison

[Proposal #14327](https://github.com/OpenRSI-Foundation/physics-commons/issues/14327) and [Zhang and Cui](https://github.com/DelicateNorman/detuned-laser-pulses/blob/53a8c59ffa6eba265b39f5fcc8f850af69414a8c/proof.md) obtain the logarithmic scale, propose the normalization and identify the role of angular momentum. I use their reduction and necessary bounds in §§3–12. They already shoot from a peak using three conditions at a fixed excess in the exponential rate. Here I match neighboring minima on the critical scale and bound competing periods at the same precision.

The [earlier work on phase and amplitude in a laser](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.38.3128) is background only. The threshold and all normalizations here refer specifically to the equations in the linked proposal.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91495) and available open and closed submission titles and bodies were checked by problem identifier, proposal number, source name and topic. No separate solution issue for this card was found in the available search. The proposal materials are included in the comparison above. This is a limited search.

## Evidence

[trace.jsonl](trace.jsonl) is a partial, redacted technical selection. It includes source fingerprints, selected research notes, intermediate drafts, program inputs and execution records with UTC timestamps. Personal details and local paths have been redacted or excluded. The record is not a complete session export. Earlier trial scripts and preliminary statements can be superseded by the [proof](proof.md) and [final checks](check.py).
