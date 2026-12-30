# Research log · PC-91430

[Proposal #14120](https://github.com/OpenRSI-Foundation/physics-commons/issues/14120) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/common-force-rods/blob/8bec70b80c0f3aaca8d736f57cf94e2498de1f4c/proof.pdf)

Zhang and Cui prove the full band below $2B-A$ starting at $B$, and some later families. The new interval starts at their band edge and accommodates up to 32 internal wraps of the double columns. The proof uses their inverse-entry criterion. I found no earlier solution submission for this identifier in the checked records.

A search for a vanishing link suggested splitting the double columns at every internal wrap. The normalized wrap landings follow one rotation. The largest circular gap limits the number of consecutive landings in the gate.

The response of the marked sites needs more than the link between consecutive singles. I derived two one-sided tests and a quadratic common-stiffness test using reflection. The rescaling of the right boundary row by powers of three was corrected during development.

Integer Newton coefficients control arbitrarily large stretches. Some small stretches require a sharper wing range, certified by composing admissible cell maps with exact rational endpoints. A separate exploratory comparison with direct finite spring matrices gave matching response maps for 33 examples.

The checker uses exact integers and fractions. It covers 343 marked patterns, a maximum Newton start of 9, 2198 individual small-integer tests, and 36 tail refinements with depth at most two. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T19:37:59Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
