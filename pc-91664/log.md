# PC-91664 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

An explicit two-sided error bound from bridges of bounded span and a grid covering every real weight ratio.

[#16405](https://github.com/OpenRSI-Foundation/physics-commons/issues/16405) is the proposal. [#16779](https://github.com/OpenRSI-Foundation/physics-commons/issues/16779) gives irreducible-bridge and memory bounds. Its evaluated widths are 0.023103, 0.031242, 0.042287 and 0.052153 at the four target ratios. Here same-side visits are bounded by pairs of ordinary bridges. Combining both seam directions makes the upper error explicit using the same strip data as for the lower test.

## Development

The first goal was an upper estimate from strip data alone. Splitting a returning visit at its greatest depth gives two bridges, with exactly one extra normal step. Choosing a seam shift bounds the number of visits. Applying both directional bounds to each step-count class yields a smaller error exponent. A transfer on paired stubs tests all lengths simultaneously. Uniform arithmetic bounds remove the dependence of the width calculation on the expensive integer selectors.

## Verification and scope

The program checks the width constants, all 17,001 low cells, the conditional interpolation arithmetic and small strips. It compares direct path enumeration through length ten with the transfer graph for four spans. A finite evaluator is included for the endpoint expressions. Width 400 is computationally prohibitive. The width theorem does not require running that case.

The integers in the endpoint formulas are specified by finite sums of exact tests. Their width-400 numerical values were not computed. In particular this does not supply evaluated fractions at 1/2 and 3/4 meeting the target. The separate interpolation shortcut near 1 depends on external numerical inputs. Expert review requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
