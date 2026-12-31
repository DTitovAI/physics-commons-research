# PC-91097 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Can an extra initial descent be necessary in the three-ramp reduction, including at vanishing slope with temperature ratio tending to one and arbitrary moving budget?

Zhang and Cui [#9637](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637) treat low rejection at fixed parameters. I use the three-ramp reduction, variation and uniform large-slope theorem of Soga [#10224](https://github.com/OpenRSI-Foundation/physics-commons/issues/10224). Ma [#12434](https://github.com/OpenRSI-Foundation/physics-commons/issues/12434) proves low-slope uniqueness with the temperature ratio bounded away from one and restrictions on the budget. The new result keeps both slope and budget unrestricted in a neighborhood of equal temperatures.

## Development

Starting with the ramp reduction, I compared displacements preserving the budget. A rising ramp has strictly positive second variation under the separate endpoint accounting. The remaining descending-window bound needs a correction at the common valley. Near equal temperatures the first contrast term is convex. Comparing the two means before taking limits and retaining the shared intersection term allows the scaled contrast to stay finite. A residual-life estimate controls the right window even when its length diverges. At fixed temperature contrast the corresponding global convexity fails.

## Verification and scope

The check exercises ten signed valley displacements, 120 marginal samples and 156 window pairs. It verifies the last rational bound exactly. The floating tests are diagnostics and give no numerical guarantee on the temperature threshold.

The threshold $r_0$ is nonconstructive. The proof gives existence, with no uniqueness claim. Arbitrary temperature contrasts remain open here. The exact finite-contrast correction is increasing and bounded in frequency and hence cannot be globally convex. Please check the contact term in (1) and the limiting estimates (3)–(5).

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. JavaScript was used for exploratory numerical calculations. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
