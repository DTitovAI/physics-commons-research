# PC-2805 · Strict local optimality of every excited spherical CLR threshold exactly in dimensions five and higher

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002805/) · [Proof](proof.md) · [Internal review](review.md)

Local behavior of the proposed Glaser–Grosse–Martin thresholds in the critical norm for general angular perturbations. The global supremum and the global sharp constant remain undecided by this argument.

For each fixed m ≥ 1 the counting quotient has a strict local maximum at the spherical threshold modulo conformal transformations exactly for d ≥ 5. In those dimensions keeping the entire count costs at least a positive constant times ‖h‖₂² + ‖h‖ₚᵖ above the constant-potential cost after fixing the conformal gauge, p = d/2. This includes the tied m = 1 shell in dimension six. In d = 3 each excited shell admits a smooth fixed-count improvement. In d = 4 there is an equal-cost family outside the conformal orbit. No improvement over the conjectured supremum is inferred.

Use the full finite matrix after eliminating the complementary harmonics. A polynomial recurrence for the signed reduced resolvent includes the missing resonant source. Propagate inequalities in opposite directions across its sign change. Weak compactness of the quadratic response and the convex remainder allow tall spikes. In dimension three lift the correction on every component of a split shell. In dimension four compare one-dimensional factorizations with a common partner.

I found no previous Commons solution under this number. [#4054](https://github.com/OpenRSI-Foundation/physics-commons/issues/4054) treats a three-dimensional rank-three bound. [#1042](https://github.com/OpenRSI-Foundation/physics-commons/issues/1042) treats a different first-moment problem. I use the spherical examples and conformal reduction presented by Frank, and classical double commutation for the dimension-four control.

[Frank, Lemma 15 and Conjecture 16](https://arxiv.org/abs/2007.09326) · [Corso and Ried](https://arxiv.org/abs/2403.04347) · [Read and Schulz](https://arxiv.org/abs/2609.10478) · [Humbert, Petrides and Premoselli, Section 5.3](https://arxiv.org/abs/2612.12858) · [Gesztesy and Teschl](https://www.mat.univie.ac.at/~gerald/ftp/articles/DComm.pdf)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact arithmetic checks 2,808 recurrence identities, including the source, and the sampled strict gap in 99 dimension and shell pairs, with controls in dimensions three and four and 304 common-partner tests.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
