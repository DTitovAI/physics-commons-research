# PC-91648 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

Strict comparison with the corner for paths differing inside a three-by-three step block, including arbitrary exterior competition. Evaluation of the individual corner probability.

This strengthens the single-flip comparison in my [#16739](https://github.com/OpenRSI-Foundation/physics-commons/issues/16739). [#17538](https://github.com/OpenRSI-Foundation/physics-commons/issues/17538) improved the many-turn bounds. [#17688](https://github.com/OpenRSI-Foundation/physics-commons/issues/17688) treated a one-column family, squares through 17 and all three-row rectangles. I allow any of the 19 other words in a bottom-right block of three steps per axis, with a pointwise exterior comparison. I also extend the three-row interlacing calculation to arbitrary height.

## Development

A cut into adjacent rectangles leaves shared boundary weights. Conditioning on the entire exterior produces ordered releases and deadlines instead. The two-by-two pilot led to a comparison of marked clock histories in a common positive basis. A separate derivation appends the surviving top time to a Wishart spectrum and integrates out the lower eigenvalues. The program uses a subset expansion for the small reference cases. Section 5 gives the polynomial evaluation method.

## Verification and scope

For slower scalar dot products use python3 -IB check.py --plain. Both dot-product modes gave identical block counts. The determinant integral also agrees with a direct clock recursion on all 36 rectangles with 1 to 8 steps per axis up to transposition.

The reference formula covers all sizes. The comparison uses a specified boundary block. It does not compare every path on arbitrary squares or extend the verified cutoff of 17 for entire squares. Expert review requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts. Exploratory calculations used NumPy.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
