# PC-91698 · Short-string escape, perturbative spectral bounds and a Haar truncation estimate for a repeated two-qubit gate

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 2–3 give a uniform last-return bound and its perturbation estimate. Section 4 is an independent Haar sublevel argument. Section 5 treats continuous families of reference gates with a different, length-dependent constant.

## Reproduction

Run python3 check.py with the standard library. It checks two-qubit conjugation, the binary characteristic polynomial, exact ranks for both offsets through length 20, and interpolation factors. The all-length and probability statements are analytic.

## Scope and provenance

The ambient Haar estimate is too weak for arbitrary exponential tails. The dual-unitary family has zero ambient Haar measure. The proposed answer leaves the full almost-everywhere claim open.

[Xiaotian Li, problem proposal #17956](https://github.com/OpenRSI-Foundation/physics-commons/issues/17956) · [De Roeck, Hannani and Mehta, Thm 3, Corollary 4 and conclusion](https://arxiv.org/abs/2612.44921) · [Sommers, Huse and Gullans, Clifford propagation](https://arxiv.org/abs/2210.10808) · [Holden-Dye, Masanes and Pal, solitons](https://arxiv.org/abs/2312.14148) · [Foligno and Bertini, Thm 1](https://arxiv.org/abs/2408.16750) · [Bertini, Kos and Prosen, dual-unitary background](https://arxiv.org/abs/1904.02140) · [Clifford thermalization background](https://arxiv.org/abs/2601.00511)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
