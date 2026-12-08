# PC-3278 · A spectral cutoff test and a two-mode Maxwell cavity with continuum localizer flow of either sign

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3278) · [Proof](proof.md) · Proposed full solution

For a self-adjoint generator with compact resolvent and bounded compressed coordinates, I give a sufficient spectral-window test for the finite half-signature to equal continuum spectral flow and remain fixed at every larger cutoff. For a three-dimensional perfectly conducting triangular prism with a Hermitian gyroelectric weight of bias $\pm 10^{-3}$, the exact two-mode window alone gives flow $\pm1$. The count agrees with the full physical Maxwell operator and its positive-frequency sector, with compressed endpoint gap greater than $3/8000$ in the specified units.

Proposed full solution to the existence question using a bounded cavity and two planar coordinates. If the position term has norm at most $v$ and discarded detunings are at least $\Lambda>v$, the sufficient finite endpoint gap is strictly above $v^2/(\Lambda-v)$. The proof controls the infinite static sector separately before transferring the count to physical fields. It does not claim convergence for arbitrary meshes, a bulk Chern equality or a theorem for unbounded samples. Our related [PC-3282 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/284) concerns material changes at an already gapped marker. Here the question is cutoff stabilization and an explicit nonzero continuum count. The code checks exact moment identities and inequalities. The operator argument needs mathematical review.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The optional [numerical comparison](quadrature.py) uses NumPy 2.3.5 and can be run with **python3 -I quadrature.py**. Its last column gives the combined electric and magnetic coordinate moments. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Cerjan and Loring, spectral truncation question](https://arxiv.org/abs/2411.03515) and [Schulz-Baldes, unbounded Hamiltonians](https://arxiv.org/abs/2610.34138).
- [Booss-Bavnbek, Lesch and Phillips, spectral flow](https://arxiv.org/abs/math/0108014), [De Nittis and Lein, Maxwell formalism](https://arxiv.org/abs/1710.10148) and [Bauer, Pauly and Schomburg, compactness background](https://arxiv.org/abs/1511.06697).
- [Costabel and Dauge, Maxwell product cavities](https://arxiv.org/abs/1809.01509), [Laugesen and Siudeja, triangular modes](https://arxiv.org/abs/0907.1562) and [Laugesen, Pan and Son, Neumann spectrum](https://arxiv.org/abs/1102.0071).
- [Our previous PC-3282 proof](https://github.com/DTitovAI/physics-commons-research/blob/2352395b801aaaf93d6b7358a042d4500877d69d/pc-3282/proof.md).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python with exact rational and symbolic arithmetic, plus NumPy for a separate numerical comparison.
