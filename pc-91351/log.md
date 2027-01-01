# PC-91351 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The even-index inequality for arbitrary bounded planar open sets with rotation symmetry of order r at even indices not divisible by r, with a second index gained.

[#13178](https://github.com/OpenRSI-Foundation/physics-commons/issues/13178) asks about every bounded planar open set. Levitin and Polterovich use the complex derivative and an alternating pairing at odd indices. Cao [#14402](https://github.com/OpenRSI-Foundation/physics-commons/issues/14402) proves strict quantitative one-index comparisons on rectangles and three triangular families, with transfer results. Here a symmetry obstruction to invertibility gives an even-index two-step comparison without a shape or boundary regularity assumption within that symmetry class.

## Development

The two derivative directions first gave adjacent-sector capacity bounds. The alternating matrix on a single low space simplifies the count, since even nullity adds two independent directions. The endpoint argument distinguishes nonpositive from strictly negative directions by projection to the lower Dirichlet modes. A balanced abstract pairing can be nonsingular, so character counting alone cannot settle the general question. Keeping the small singular values gives a quantitative replacement.

## Verification and scope

Exact checks cover cyclic character profiles through order eleven with multiplicities up to three, explicit skew ranks for small dimensions, scalar perturbation inequalities and clamped polynomial integrals on a disk. These are diagnostics and do not approximate the spectrum.

The derivative shifts rotational character by one. Nonsingularity would force equal counts in every character, and alternating rank is even. The argument at the load handles ties. The unrestricted even-index comparison remains open here, including the balanced case. The quantitative estimate need not have zero correction.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

## Revision · 1 January 2027 UTC

Compared the statement with E. Ercan, Zenodo 25750686, Corollaries 1.3(iii), 3.2 and Theorem 1.4(i). Applied the trace inequality to every element of the cyclic group and used Parseval to classify exactly when its integer rounding gives less than two. The finite-character extension of the neighboring-mode comparison narrows the remaining profile further. The proof now specifies the scope of this comparison and does not claim first priority for all even cuts. Exact checks exercise the profile classification through order eleven.

The existing technical selection in `trace.jsonl` covers the initial work. This dated note and the revised source and outputs document the correction separately.
