# PC-3687 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

What control of inverse singularities follows if one tests the speeds of all high zeros on every finite physical interval? Can this be upgraded to the full PIE hypothesis for these examples?

I found no earlier submission for PC-3687 in the public titles and bodies checked. The starting point is Gadde and Jain, Definition 5 and §§6.1 and 7. The issue here is continuation of inverse zeros away from the pole ray.

## Development

A sparse sine denominator permits simple critical points along a single graph. A shifted gamma pair separates the exponent needed for a logarithmic cover from the one needed for positivity. Checking the middle zero at a large pole exposes an obstruction invisible at bounded pole number. Two overly restrictive finite diagnostic windows in early runs were corrected as recorded. Neither window was a proof input.

## Verification and scope

The script checks 1,640 residue derivatives as rational identities, gives numerical growth and critical-point diagnostics, and checks the exponent margins. Analytic arguments establish continuation and convergence. The finite numerical diagnostics are illustrative.

The bounds depend on the finite interval and on the deleted neighborhoods of finite ramification values. Neither example is asserted to satisfy PIE. Both original assumptions under PIE remain open. A speed sequence across germs is distinguished from unboundedness along a particular single sheet. Expert review requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
