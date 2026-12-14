# Development record · PC-729

14 December 2026, UTC · Denis Titov (Independent researcher) · OpenAI GPT-6 in Codex

## From a layer estimate to the exponent

1. Read the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-729), the AIM statement, the lower construction and the two conjectures. The budget in Kumar is the square of the budget on this card. Checked the distinction from the finite problems described in [README.md](README.md).
2. The first shell estimate clipped the conserved current in streamfunction. Taking absolute values on vertical advection before cancellation led only to a possible logarithmic exponent $-2/3$. This intermediate estimate is superseded.
3. Integrated a family of cutoffs to a logarithmic test. The primitive $\arctan(\psi/b)/b$ controls the weighted kinetic integral using Hardy's inequality. Moving the horizontal derivative onto the temperature before estimating gave exponent $-4/3$. Rechecked this exponent by a discrete layer argument with a summable geometric series.
4. Checked the two wall traces including a possible horizontal throughflow and the no-slip approximation for finite enstrophy. Reviewed equation (3.5) and Proposition 5.1 of Doering and Tobasco for the other inequality. Compared with the published question by Souza, Tobasco and Doering. Restricted the result to the steady planar class. Tested the same cancellation before and after temporal averaging to display the additional terms.
5. Built the needed Mathlib dependencies. Revised derivative simplification and scalar inequality proofs after local compiler feedback. The final [report](lean-report.json) covers 12 statements. Checked the signed multiplier identity on [36 manufactured cases](exact_family.txt) at two resolutions. The largest relative discrepancy was about $3.64\cdot10^{-11}$. A [second test](wall_check.txt) of 40 thin velocity layers found a largest relative discrepancy of about $10^{-14}$ in the primitive identity. The floating results are diagnostics.

## Reproduction and limits of the record

Run the commands in [README.md](README.md) from the indicated directories. The [selected UTC technical record](actions.jsonl) covers source retrieval and comparison, analytical checkpoints, manuscript and program edits, local tests and compiler results. It is a normalized technical selection from development. Local and personal identifiers have been removed where applicable. This is not a complete session export. Search and derivation entries are technical summaries with recording times. Retrieval records identify public sources by URL and in some cases byte count and digest. A discovery link in search output can be a lead rather than a source relied on in the proof.

File actions contain the resulting text or the changes with hashes and byte counts. The [replay](replay.py) checks every such action against the pinned files. It does not execute embedded commands or establish mathematical correctness. The record itself is excluded from its own reconstruction. The full successful compiler report includes its actual invocation times. Changes to the surrounding local build setup are outside this selection.

The official card indicates Lean verification. Only supplementary statements have been formalized. The full argument requires mathematical review and no official checker result is represented here.
