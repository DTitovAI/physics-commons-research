# Research log · PC-91452

[Proposal #14191](https://github.com/OpenRSI-Foundation/physics-commons/issues/14191) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/thomas-round-trip/blob/0102c2834d2b01a6f20cbf975b01d64828e9f9d4/proof.pdf)

I used the three-turn characterization of Zhang and Cui. Local persistence of a chosen maximizer alone leaves possible exchanges with another branch. I instead counted all admissible roots of the three equations.

Differentiating the radial action leads to a finite-part form. I used a fractional linear change to balance the four roots and the zero mean to bound the location of the cut. Centering the test quadratics and treating the endpoint terms separately gives the inertia.

I checked all ways in which a root can leave the admissible domain on a bounded curvature interval. I also compared the moving-root derivative with a numerical finite part integrated by parts in the original affine turn coordinate.

At nine parameter values including the Euclidean limit, the test compares the finite-part matrix to finite differences of three integrals with moving endpoints. It also doubles the quadrature grid. No numerical determinant enters the argument. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T14:53:33Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
