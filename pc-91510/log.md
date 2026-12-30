# PC-91510 · technical work log

30 December 2026 UTC · Denis Titov · assisted by OpenAI Codex

I started with two coordinate modes of a disk concentrated at a boundary point. The tangential one suggested Neumann data while the normal one suggested Dirichlet data. An approach through a global harmonic conjugate presented a difficulty on nonorientable surfaces. The mod-two degree of the pair instead gives an area lower bound without an orientation.

Using the flux to define the mass leaves one diagonal correction zero. A second harmonic changes the two entries in opposite directions. Even after this balancing a test subspace alone only gives upper bounds. I used the compact trace on a fixed disk after extending across the chart, then exhausted the disk interior to avoid any artificial energy from the extension. On a periodic strip the positive modes cancel in the regular sum. The constant mode fixes its strict sign.

## Direct comparison

[Proposal #14680](https://github.com/OpenRSI-Foundation/physics-commons/issues/14680) by Xiaotian Li asks for the strict inequality in [Open Question 5.39](https://arxiv.org/pdf/2212.12528v2#page=78). [Matthiesen and Petrides](https://arxiv.org/abs/2006.04364) cover annuli and Möbius bands. [Chen and Yang, Remark 1.4](https://arxiv.org/pdf/2612.16192v1#page=5) explain the remaining strictness question.

See also [Isoperimetric inequalities involving Steklov eigenvalues on surfaces](https://arxiv.org/abs/2508.10721). The higher-index implication stated separately at the end uses Chen and Yang, (1.8). No independent proof of their comparison is claimed.

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91510) and available open and closed submission titles and bodies were checked by identifier, proposal number and topic. No separate solution issue for this card was found in that sample. The search is limited.

## Evidence

[trace.jsonl](trace.jsonl) is a partial redacted technical selection with UTC timestamps. It includes source comparisons, selected research notes, drafts, program inputs and execution records. Personal details and local paths have been excluded. This is not a complete session export. The calculations are internal consistency tests. The witness density and its strict gain require expert reading of the analytic argument.
