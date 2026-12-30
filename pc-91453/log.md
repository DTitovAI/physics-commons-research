# Research log · PC-91453

[Proposal #14231](https://github.com/OpenRSI-Foundation/physics-commons/issues/14231) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/dielectric-force-sign/blob/381bde8cd679f5794ff4c2c6ded83a6b6cfa9d29/proof.pdf)

A plane limit and finite truncations suggested inward motion of the force zeros. They did not give a sign theorem. In some near-contact trials individual diagonal-to-cross ratios had slopes of opposite signs close to the conductor limit.

I expanded the energy by reflections. A return to a monopole ends the path. The unrestricted two by two series can be inverted to impose this rule. The contact derivative has cancelling poles at extreme radius ratio, which must be removed before using intervals.

The first four coefficients from a separate degree-indexed translation calculation at four ratios agreed to eight displayed decimal places. The actual certificate uses 16 pairs, bounds the remaining series by a geometric sum with cubic weights and rounds all interval operations outward.

The program checks 969 closed subintervals with outward integer arithmetic and rational comparisons. It bounds three normalized sums by 0.812032, 0.998910 and 0.884226, respectively. The analytic tail bound treats every reflection length above 16 pairs. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T17:07:46Z identified the proposal. Related keyword matches concern different questions. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
