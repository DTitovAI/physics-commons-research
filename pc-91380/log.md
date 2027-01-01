# PC-91380 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The first two odd orders beyond the reported searches through 13, allowing irregular graphs and arbitrary algebraic degrees.

Kuprel reports the earlier searches. I use the five-row theorem from [#14586](https://github.com/OpenRSI-Foundation/physics-commons/issues/14586) and the dyadic gap lemma from [#15467](https://github.com/OpenRSI-Foundation/physics-commons/issues/15467). The spectral degree restrictions there and the high-degree counts in [#16235](https://github.com/OpenRSI-Foundation/physics-commons/issues/16235) leave open spectra with many high-degree roots. The new discriminant test works on all degrees and is combined with an exhaustion of possible affine Perron profiles.

## Development

I separated the large dyadic class according to degree parity and the common residue, then compared the valuation of the discriminant with a real upper bound at fixed variance. I also removed the entire rational Perron factor. A quotient bound attempted in the unit case was too weak at small orders. The full discriminant suffices there. For the remaining even degrees I normalized by the maximum Perron entry, enclosed a monotone crossing, and applied the summed eigenvector equation to the last candidates.

## Verification and scope

Integer comparisons certify discriminant bounds. A C++ search tests 954,232 and 11,454,180 pairs of extreme neighbor profiles respectively. The crossing is bracketed with integer sign checks. The only remaining tuple forces the integral Perron root 8, excluded analytically.

The general odd-order existence question remains open from 19 onward. The proof identifies the two imported lemmas. The computation checks the inequalities and profile exclusions, without relying on a census of graphs through 13.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, C++17 with signed 128-bit integers and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Exploratory estimates and failed checks are superseded by the proof and final successful run. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

## Revision · 1 January 2027 UTC

The reviewer's example has $C=10$, so the proposed linkage deduction for $\bar y=s$ was invalid. The new argument uses differences of squared entries, cancelling $C$. The stronger congruence on odd vertices and the weaker one on even vertices restrict the degree sets. The same rational bracketing and balance test now covers both the even family and the 25 and 56 mixed sets. No mixed profile survives. The order-15 and order-17 statements remain unchanged. The counters certify the finite check conditional on the analytic lemmas.

The existing technical selection in `trace.jsonl` covers the initial work. This dated note and the revised source and outputs document the correction separately.
