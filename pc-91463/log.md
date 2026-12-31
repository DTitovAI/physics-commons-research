# Research log · PC-91463

[Proposal #14279](https://github.com/OpenRSI-Foundation/physics-commons/issues/14279) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/split-circle-film/blob/97bdae05e9227d4c3df16a3caca5068554296b7a/proof.pdf)

Zhang and Cui establish the leading small-height equivalent and long-height estimates, with endpoint signs for fixed steps. Their Section 7 suggests a numerical boundary equation. I construct the physical graph from that equation, prove invertibility and obtain differentiated short- and long-height expansions. I found no prior solution submission under this identifier in the checked records.

The target was to compare all steps by the change of a single logarithmic derivative. The conformal trace in the proposal suggested using normalized turn density as the unknown. Recovering both semicircles from this density avoids assuming smooth traces at the two corner jumps.

The first proposed spectral sign argument only applied at infinite aspect. I replaced it at finite aspect by a variation at fixed physical height, bounded near the collapsed sides, followed by a cutoff test. For short heights the long-strip kernel separates into a linear part and logarithmic images. The whole-line reference becomes diagonal after subtracting the mean and taking the even angular modes.

The first moment of the omitted density differs from that of the reflected correction. A weighted estimate preserves that effect through the inverse, giving the quadratic term. Finally I differentiated the discrete system and compared the force with the center displacement. The compact-range sign still requires certified bounds.

Three midpoint sine grids test the displacement, the short-end coefficients, the leading large-height amplitude and the derivative sign pattern. The computations use floating point and do not establish signs between samples. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T20:22:29Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Compared the two asymptotic terms and the sufficient condition in the source with the converse in this submission. Replayed the local diagnostics and clarified the division of credit.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
