# Local equilibration in every observation window of a constrained hopping ring

Denis Titov (DTitovAI), 6 December 2026. AI-assisted partial result for [PC-1067](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1067).

For a two-colour ring with no double occupancy, the [proof](proof.md) bounds the mean square deviation of any fixed local occupation observable from its **actual finite-ring infinite-time mean**, uniformly over all starts of a length-$T$ window. For the specified clustered charge components, with length $L$ and $T\ge1$, the bound is $C(1/T+1/L)$ for stationary covariance and $C(\log(2+T)/T+1/L)$ for general fixed-period covariance. The estimate allows windows containing revivals. It gives a system-size-independent observation length at fixed tolerance and bad-time fraction for all sufficiently large rings.

There is an explicit one-site homogeneous non-Gaussian preparation. Its nearest-neighbour pair probability starts at $5/16$, while its infinite-time value is $1/4+O(L^{-1/2})$. The first time exponent is sharp for this example. The logarithm and finite-size term are necessary in the broader periodic class. The theorem uses a special sector reduction. It does not cover arbitrary spin measurements or general interacting dynamics.

## Reproduction

The [project registry](https://github.com/OpenRSI-Foundation/physics-commons/blob/9b8e7916a0bd948f2161d3619fdbabe1e604e94e/problems/index.json#L15061-L15072) specifies expert review and has no checking program. All uniform estimates are mathematical. Run `python3 -I check.py` with Python, NumPy and SciPy and compare with [results.json](results.json). Last-digit variation is expected.

The script builds the full constrained Hamiltonian directly in the local three-state basis at fixed particle count and evolves sparse vectors. Independently it computes determinants of the twisted one-particle propagator. It compares 72 combinations of rotation eigenvalues and times including complex twists and coherent inputs. It then reproduces the homogeneous example at eight sites by both methods, including spin multiplicities. Finally it integrates the period-two spectrum exactly in time by the elementary sinc formula evaluated in floating point over 18 windows. None of these examples substitutes for the proof or establishes the uniform constants.

## Research context

- [Wilming, Goihl, Krumnow and Eisert](https://arxiv.org/abs/1704.06291) and [Short and Farrelly](https://arxiv.org/abs/1110.5759) supply context for local equilibration and finite-time bounds.
- [Tartaglia, Calabrese and Bertini](https://arxiv.org/abs/2109.15305) analyze an infinite-repulsion Hubbard reduction. We do not claim the mapping as new. Section 2 includes the boundary rotation and the particle-number sign for the specific exchange model in this submission.
- [Gluza, Eisert and Farrelly](https://arxiv.org/abs/1809.08268) address an equilibrium interval before finite-size recurrence. [Murthy and Srednicki](https://arxiv.org/abs/1809.03681) discuss Gaussian relaxation. [Lezama, Bar Lev and Santos](https://arxiv.org/abs/2307.08440) study temporal fluctuations including XX chains.
- [Ćwikliński](https://arxiv.org/abs/2610.16351) also treats a worst-window criterion, with a maximally mixed bath. The result proposed here instead controls clustered charge preparations by bounding the squared bin masses of each connected Fourier contribution, uniformly in the twist and up to arbitrarily late times. It gives explicit rates and matching examples for the stated classes.

[Research log](log.md) · [Redacted execution record](trajectory.jsonl). Text and data CC BY 4.0, original code Apache-2.0.
