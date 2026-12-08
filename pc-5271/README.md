# PC-5271 · Chern number recovery from nonlinear multipulse contrasts without an unpumped response measurement

For gapped two-dimensional class-A independent-electron crystals with $d$ orbitals per cell and Peierls coupling, I obtain the occupied Chern number from nonlinear pump–probe contrasts. A signed combination of three positive dwell times with independent momentum shifts gives a common matrix map whose lost subspace is invisible to the probe, so at most $2(d^2-1)$ pump lengths per delay suffice for the exact ensemble inversion. I give a finite time-window filter and an alternative error bound with finite shift grids, including the correction for known displaced orbitals.

The chosen class has coherent dynamics and a filled ground-state projector. The measured combinations are nonlinear in the pump field and linear in the probe, and reconstruct an equilibrium kernel as an intermediate step. No universal single-harmonic response or experimental feasibility is claimed. The exact inversion may be ill-conditioned, and the finite-error alternative may require very high precision and many sequences. Please check the common-map reduction in (3)–(5), the one-sided probe filter and the orbital-position average.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10+ with NumPy (tested with NumPy 2.3.5). The tests include exact signed recurrences, direct pulse enumeration, an orbital mixing control and five floating-point simulations on a 36 by 36 momentum grid. The complementary band integrals are computed separately. Numerical ranks and last digits can depend on the linear algebra library. The proof covers the continuum and includes a separate uniform error estimate. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Neufeld et al., limits of harmonic signatures](https://arxiv.org/abs/2303.17300) and [review of optical symmetries](https://arxiv.org/abs/2503.19433).
- [Li et al., distinguishing surface and bulk responses](https://arxiv.org/abs/2604.06051).
- [Tran et al., quantized circular dichroism](https://arxiv.org/abs/1704.01990).
- [Ünal, Mueller and Oktel, fractional Hall response after a quench](https://arxiv.org/abs/1608.04395).
- [Sufyan and Neufeld, double circular dichroism](https://arxiv.org/abs/2604.21121).
- [Schüler et al., light coupling in tight-binding models](https://arxiv.org/abs/2101.01143).
