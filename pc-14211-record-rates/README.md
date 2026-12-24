# PC-14211 · A fixed-deficit criterion for the mixed-bath redundancy law and an equal-entropy counterexample in dimension three

**Proposed full solution.** At fixed deficit and under the stated pure calibration, when does the same dephasing interaction give the redundancy ratio $1-h/\log d$ for a diagonal mixed input of entropy $h$?

For product baths of fixed local dimension, let the pointer entropy $H$ grow with $\log D=O(H)$ on $D$ labels and $N/H\to\infty$. Use finitely many site types of limiting frequencies $\alpha_j$. Draw independent site columns of controlled unitaries with common type law within a column and pairwise independence across pointer labels. Freeze the array for both inputs. Set
$$
 r_\rho=\sum_j\alpha_j\left[S(\mathbb E_j U\rho U^\dagger)-S(\rho)\right]>0 .
$$
The typical redundancy ratio tends to $r_{\rho_h}/r_{\rho_0}$. With one type and pure average $I/d$, the proposed law holds exactly when the mixed average is also $I/d$. It holds for every ordering of a fixed nonuniform spectrum precisely when every basis projector averages to $I/d$.

A two-sided fragment estimate clips each label's self-information at the accumulated one-site rate before averaging. Inverting that profile treats a fixed deficit without changing the pure prefactor. A separate bound handles initial system coherence. The proof also provides fixed-array criteria.

For a deterministic array of qutrit permutations satisfying the pure calibration, moving the large weight in $(1/2,1/4,1/4)$ from the first to the second basis state changes the limiting ratio from about 0.053605 to 0.034439. Dimension three is minimal for this failure in the balanced single-type class.

The claim answers the question asking for conditions. Necessity is within the stated rate class. The counterexample rules out deducing the formula from the pure calibration and the entropy alone. No classification of arbitrary correlated arrays is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks pair counts for affine arrays, the two averaged states, the finite prior crossings and the deterministic information bounds on qubit examples. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-14211](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14211) · [Zurek, Section 4.2.3, equations (4.33c–d)](https://arxiv.org/pdf/2208.09019#page=67) · [Zwolak, Quan and Zurek, Section V](https://arxiv.org/abs/0911.4307) · [Winter, typical projectors](https://arxiv.org/abs/quant-ph/9907077) · [Winter, entropy continuity](https://arxiv.org/abs/1507.07775)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
