# PC-90575 · Power-law robustness for single-source Bell self-tests of pure states entangled across every cut

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090575/) · [Proof](proof.md) · [Internal review](review.md)

The entire exact question, with a proposed robustness extension for each fixed target. The exact conclusion is already claimed by Han and Bu. The additional claim is a power bound on vector error for a finite test, with no a priori upper bound on the finite device dimensions.

For each fixed finite pure target entangled across every cut, a finite one-source Bell test on the original $n$ sites gives vector error at most $C_\psi\epsilon^{2^{-8n}}$ on any purification when every table entry is within sufficiently small $\epsilon$ of its ideal value. The two orthogonal branches extract the target and its simultaneous complex conjugate, with total squared weight one. The constants can depend on the test and target but are independent of the physical dimensions and auxiliary spectra.

Transfer weighted amplitude matrices between conditional tests through a joint remote event. Only a fixed ideal Schmidt range is inverted. Combine the two possible phase comparisons with a common frame, a star of two-level tilted tests and a cut-by-cut spectral gap.

[Proposal #4152](https://github.com/OpenRSI-Foundation/physics-commons/issues/4152) by Qingyun Qian. No earlier Commons solution for this number was identified. This extends the exact preprint of [Han and Bu, Theorem 1](https://arxiv.org/abs/2612.30464), using their conditional geometry, interference comparison and extraction circuit. The earlier [Balanzó-Juandó et al. result](https://arxiv.org/abs/2412.13266) concerns qubit targets. I claim no priority for exact certification.

[Han and Bu, arXiv:2612.30464](https://arxiv.org/abs/2612.30464) · [Balanzó-Juandó et al.](https://arxiv.org/abs/2412.13266) · [Open Quantum Problems N7](https://openquantumproblems.com/p/N7)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local floating-point checks cover 40 tilted identities, 36 ideal saturations, 12 real Gram matrices, both phase geometries, a commuting-flip counterexample to dropping a test and five weighted column cases.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
