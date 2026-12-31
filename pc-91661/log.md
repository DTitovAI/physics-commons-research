# PC-91661 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem

No earlier solution submission located. [#16467](https://github.com/OpenRSI-Foundation/physics-commons/issues/16467) is the proposal. Zhang, Han and Zhang give the limiting worst defect and ask what happens at the threshold. Trotta et al. study purity statistics for equal-modulus states.

## Development

The equal-modulus ensemble turns each normalized purity into a constant plus a signed sum over rectangles. The mean over cuts need not control the worst cut. The proposed change of phases uses the average of the gradients. Classifying shared corners of two rectangles controls fluctuations of the resulting directional derivatives. A simultaneous moment estimate then permits one small step. The same overlap count works for both parities. An initial two-qubit diagnostic had zero derivative and could not distinguish the sign. Replacing that test input by a single imaginary phase makes the comparison sensitive to both sign and scale.

## Verification and scope

The script compares derivatives by two formulas on 76 cuts, checks small-size Fourier multiplicities through six qubits, tests the overlap sums at 200 sizes and verifies the integer comparison for k=512. The general argument is analytic.

A shared phase correction makes every cut improve simultaneously. The sufficient size is conservative. Section 4 gives the key Fourier multiplicity estimate and Section 7 tracks explicit constants. Expert review requested. There is no checking program on the card.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
