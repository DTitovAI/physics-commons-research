# PC-5539 · Constructing the purified Gibbs MPS in polynomial time at every fixed temperature for 1D power-law chains

I give a deterministic algorithm that constructs a normalized matrix product state within Euclidean distance $\epsilon$ of the canonical purification in polynomial time in $n$, $1/\epsilon$ and the input bit length, for the stated fixed parameters and $\eta>2$. To address the construction question left by Theorem 7 of Kim et al., the algorithm joins intervals in a balanced tree by quantum belief propagation at $\beta/2$. An additive bound on compression error against a reference with bounded Schmidt $p$-norm keeps the bond dimension polynomial without requiring access to that reference.

This is a proof of a complexity bound for fixed parameters. It uses rational input or efficient precision access and a fixed efficiently computable inverse temperature. The polynomial degree can be very large. The code tests the filter, two-site merge, four-site reference recursion, gates and compression. It is not a large-scale solver. Please check in particular the per-cut interpolation in Sections 1–2, the additive projection estimate in Section 3, the rank reset in Sections 4–6 and the bit-complexity argument in Section 7.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer and NumPy (tested with 2.3.5). The tests include degeneracies, nonadjacent gates on both legs, finite quadrature, two temperatures on four sites, exact rational rotations and the reference-distance inequality. General accuracy and polynomial complexity require the proof. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Kim et al., spectral small-incremental entangling, Theorem 7 and discussion of construction](https://arxiv.org/abs/2509.12014).
- [Earlier long-range thermal simulation algorithm](https://arxiv.org/abs/2409.02819).
- [Hastings, quantum belief propagation](https://arxiv.org/abs/0706.4094).
- [Quantum belief propagation, Proposition 15 and filter formula (26)](https://arxiv.org/abs/2310.09182).
