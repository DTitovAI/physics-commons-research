# PC-1429 · A state-dependent obstruction to linear feedback

**Proposed full solution to the exclusion question.** For a normal, known input independent of the Gaussian resources, identify its smallest symplectic factor carrying non-Gaussian dependence. Return of the unconditional state, even on a subsequence, requires that entire factor to be carried noiselessly at every earlier time. For one mode any nonzero independent inaccessible linear noise column present from the start rules out stabilization. For several modes, noise on a separate Gaussian factor can be harmless.

The [proof](proof.md) gives the state construction in §2, the single-state Gaussian decoder equivalence in §4, a test for the actual controller in §5, the finite-interval obstruction in §6 and boundary examples in §7. The network test allows time-dependent coefficients and unstable drift. It does not assume that any ideal decoder can be synthesized by the available hardware. It concerns a prepared, known state, with regular Gaussian resources.

The [internal review](review.md) and [work record](log.md) describe scope and evidence. Run `python3 -I -B check.py` in this folder for [finite rational examples](checks.txt). The [technical selection](trace.jsonl) is partial. [Checksums](SHA256SUMS) cover the other seven files. Expert assessment is pending.
