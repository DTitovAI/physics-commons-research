# PC-3400 · Isospectral spin baths with different optimal state-transfer exponents

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

For each $2<\alpha<3$, two full-rank, diagonal, isospectral baths on the same chain have optimal transfer time exponents $\alpha-2$ and $1$ along a common sequence of lengths, at every fixed half-diamond error in $(0,1/2)$. All marginals on fewer than $m/8$ sites are maximally mixed for $m$ of order $L^\eta$ with $0<3\eta<\alpha-2$. At the fast protocol time a signed commutator spectral-projection witness also separates the errors for the very same control, where norm and bath-spectrum data coincide.

The question asks for existence and permits a specified power law. Controls are closed, with arbitrary bounded measurable one- and two-site terms under the stated envelopes. The slow family is existential. No efficient state preparation or finite-range exponent separation is claimed.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The finite checks verify local fibers, Pauli signs, Bell overlaps and a logical encoding step. They do not establish the light cones or concentration bound. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-3400 · Commutator subspaces and state transfer](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3400) · [Upadhyaya et al.](https://arxiv.org/abs/2608.19315) · [Chen and Lucas](https://arxiv.org/abs/2105.09960v2) · [Tran et al., encoding](https://arxiv.org/abs/2010.02930) · [Tran et al., converse](https://arxiv.org/abs/2103.15828) · Related product problem [#995](https://github.com/OpenRSI-Foundation/physics-commons/issues/995) and [#1687](https://github.com/OpenRSI-Foundation/physics-commons/issues/1687)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
