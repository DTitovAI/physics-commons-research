# PC-7067 · A necessary and sufficient gap-stability criterion from unperturbed low-energy marginals on logarithmic regions

I propose an equivalent unperturbed condition for the gap after the entire rank-$m_L$ sector in PC-7067, with no frustration-free assumption. In any fixed positive energy-density window above the ground state, test whether each frame with two half occupations admits a uniform energy decrease relative to a covering cost computed from reduced states on sets of diameter at most $\lceil(2/\mu)\log N\rceil$, where $N$ counts sites. The proof uses finite minimax duality and a rank-independent spectral compression estimate with $O(1/N)$ error at the low band edge.

The criterion is variational and can be expensive. It allows superpositions in the unperturbed spectral window and uses their finite-region reductions. The energy density is arbitrarily small but fixed as volume grows. The proof does not substitute a fixed total excitation cutoff or require internal degeneracy to persist. Please check the order of minimization in (5), spectral leakage in (7) and the growing-rank case.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer with NumPy. The script checks the occupation formula, twelve small covering and packing programs, exact energies in 24 frustrated rings, and compression with noncommuting fields at three ranks. The necessary and sufficient statement is analytic. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Stability of Frustration-Free Hamiltonians, including the discussion of extensions](https://arxiv.org/abs/1109.1588).
- [Lie-Schwinger block-diagonalization and gapped quantum chains](https://arxiv.org/abs/1812.02457).
