# PC-91659 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem

No earlier solution submission located. [#16487](https://github.com/OpenRSI-Foundation/physics-commons/issues/16487) is the proposal by Xiaotian Li. Li and Shi, Proposition 0.6, bound the normalized positive transition cost between one quarter of the predicted value and the predicted value. Remark 6.3 poses both limits. The chemical-distance results for PC-91584 concern a different observable.

## Development

The probability upper bound must handle unusually sparse boxes without discarding an exceptional event on a larger scale than the answer. Linear tangents allow such a bound uniformly. Keeping adjacent sites requires a two-site estimate with positive probability of hitting one while avoiding the other. Holding times turn the conditional mean into a Green potential. For the window a tilt in visible corridors preserves the conditional laws and produces the Euler profile after averaging. The transition uses its own penalty argument and capacitary tilt. An initial interval test subtracted the wrong first-hit term in the auxiliary calculation. The corrected diagnostic solves the two-target equations and checks them against the deleted-interval probabilities. The proof uses only a lower bound by the numerator. The three-dimensional test additionally checks strict positivity.

## Verification and scope

The exact rational tests compare 245 Poisson exponents, 288 bridge occupations, 2,256 ordered pair estimates and 576 inclusion-exclusion examples. Another 18,816 pair comparisons use a three-dimensional cube of side six and all exit types up to symmetry. These tests check finite identities. The asymptotic arguments are analytic.

The transition lower bound on the cost uses a conditional two-site vacancy estimate, tangents and the occupation-time transform. For the window the matching change of measure is supported on visible corridors so the hidden bridges retain their laws. These are infinite-lattice interlacement results. No finite-torus walk limit is claimed. Expert review requested. There is no checking program on the card.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
