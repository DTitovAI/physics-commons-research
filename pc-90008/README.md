# PC-90008 · Any positive measured fraction helps in the integrable chain

For the prescribed open Ising model at g = 0 the unrestricted threshold is zero. In units of J per spin of the isolated last quarter, the liminf of the mean additional work is at least a²/5120. The proof combines occupation-basis correlations, entropy concentration and a uniform passive-energy estimate. The other three thresholds are left open.

## Verification

Read [the proof](proof.md) and run `python3 -I check_small.py` from this folder, with assertions enabled. Python 3.9+ with NumPy is needed, tested with Python 3.12 and NumPy 2.3.5. The script compares all branches on small chains using the spin Hamiltonian and the fermionic calculation. Its finite-size values are illustrative. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Kangqiao Liu's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/297).
- [Bravyi on Gaussian measurements](https://arxiv.org/abs/quant-ph/0404180) and [Alicki and Fannes on passive energy](https://arxiv.org/abs/1211.1209).
- [Ising eigenstate entanglement](https://arxiv.org/abs/1808.08963), [Gaussian projected ensembles](https://arxiv.org/abs/2610.01209) and [information thermodynamics](https://arxiv.org/abs/2611.16329).
