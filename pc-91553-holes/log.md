# PC-91553 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

When the number $h=T-k$ of neutral sites grows, how large a period guarantees that evenly spaced attractive sites maximize the critical reward increment?

[#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) treats each fixed number of neutral sites for sufficiently large period. [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927) gives a uniform regime for sparse attractive sites. My [#16050](https://github.com/OpenRSI-Foundation/physics-commons/issues/16050) and [#16127](https://github.com/OpenRSI-Foundation/physics-commons/issues/16127) address sparse attractive sites and additional special cases. Theorem 1 of the latter gives $T\ge C k^2$. Here the new bound is uniform in the complementary count $h=T-k$.

## Development

The initial idea was to sort two translated optimizers together. At period eight, a trial pair of translates which are not optimal gives a better and a worse set after alternating the unmatched sites. Thus simultaneous improvement cannot be imposed on arbitrary translates. The proof switches to the centered inverse for holes. A tangent minorant with a threshold depending on index distance allows close pairs to be excluded before assuming an inverse bound on the true optimizer. After localization, cancellation on cyclic zero-sum kernels yields strict mixed signs uniformly in the number of holes. Crossing a translate then forces balanced spacing. The exploratory scripts in the log use NumPy. Their failure labels concern stronger sorting tests only. No numerical test is used as a premise of the theorem.

## Verification and scope

The diagnostic program performs 636 direct Perron comparisons and 5,614 comparisons at a common spectral parameter. The families overlap. These are floating-point checks, with one hole fixed at the origin, and give no explicit cutoff.

The constants are existential. The theorem applies to unrestricted competitors in the indicated range. The full problem at comparable densities remains open.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, NumPy, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Earlier drafts and exploratory diagnostics are included for context. The final proof and check.py specify the claims and tests. This selection is incomplete. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.
