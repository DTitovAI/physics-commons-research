# Research log · PC-91435

[Proposal #14165](https://github.com/OpenRSI-Foundation/physics-commons/issues/14165) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/heavy-piston-counts/blob/f9e5310a590b849829e0fab76c41a3aa5c0b8ea9/proof.pdf)

I compared the fast variables one period apart. An exact example with a balanced impulse showed that an unconditional escape assertion would be unjustified.

For coprime odd entries only the central triple is coincident. The initial ordering can change once. I treated the zero projections separately and verified the later crossings by projecting the force increments onto the three pair normals.

A strict-order diagnostic initially encountered a tie for (3,5,19). I kept that case as a second-order rational calculation, and separately tested the strict switch (5,13,43). The trajectory check in physical coordinates uses the original two-body laws and counts both kinds of impact.

Checks cover 35 degenerate projection identities, 1,675 chamber tests, a second-order order selection, a strict order switch, a bounded projection, and direct physical collisions at four mass ratios with two precisions. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T15:25:06Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Verified both gcd factors and inequalities in (6). Replaced the incorrect illustrative triple in §4 and repeated check.py.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
