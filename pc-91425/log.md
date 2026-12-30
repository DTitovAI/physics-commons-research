# Research log · PC-91425

[Proposal #14106](https://github.com/OpenRSI-Foundation/physics-commons/issues/14106) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/wigley-wave-twins/blob/31bc86e72b9dac8131354ee0677c97ce49fde086/proof.md)

I compared the integrated all-speed question with a fixed-speed signed kernel and the proposal proof. The low-degree example cannot establish a universal obstruction at high degrees.

I first compared the leading keel and waterline terms. The mixed frequency can appear at two different orders. At equal orders the angular derivatives involve three equally spaced phase slopes, forcing a common ratio. An odd-over-odd rational factor in the critical-point tests restricts the possible exponents even for real profiles.

For the construction I changed to a depth Laplace parameter, retaining three angular functions. A primitive with three coefficient polynomials loses four coefficient functions. The two translated depth intervals double this cost to eight longitudinal degrees of freedom.

I counted the endpoint distributions separately and checked that a primitive with zero source has to vanish. Thus the surplus dimension actually projects onto hull changes. A tie still survives at rank four, so the result is partial.

Exact arithmetic checks the dimension count, the transform product coefficients and longitudinal pivots. Among 36,100 test sets of four orders with two of each parity, 171 pass the necessary ratio test. These are checks of the argument, with no inference of existence from a surviving pivot set. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T18:12:59Z identified the proposal. Related keyword matches concern different questions. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
