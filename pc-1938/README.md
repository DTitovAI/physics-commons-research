# PC-1938 · A Kerr input-power floor and exclusion of a complete second-to-third photonic gap through permittivity contrast 4.02

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1938) · [Proof](proof.md) · Proposed partial result

For a simple cubic dielectric with arbitrary scalar layout and unit permeability, I exclude a complete gap between bands 2 and 3 up to permittivity ratio 4.02, above the elementary empty-lattice comparison of 3. At ratios at most 4.2 and 5 the fractional gap is at most 2% and 10%, respectively. For a passive monochromatic Kerr model with both linear and nonlinear absorption in three dimensions, I derive an explicit positive input-power floor for even two distinct steady responses, uniform over material subsets of a bounded region.

The first result uses transverse trial corrections at three face centers and a concentration inequality at a corner. It implies a necessary refractive-index ratio above $\sqrt{4.02}$ for this band pair, related to [PC-1936](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1936). The second uses power balance and the equation for the difference of two outgoing fields. In the example with normalized $k=D=V=1$, $\chi=(1+i)/10$ and $\gamma=1+i/10$, coexistence requires incoming power above $1/2000$. I submit this as partial because the estimates are specific to these constitutive assumptions and the specified lattice and band pair. They do not cover a purely real Kerr coefficient, arbitrary bands or all lattices. The calculation checks explicit constants, sample Fourier identities and integral enclosures. Review of the analytic argument is necessary.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The program encloses two torus averages, tests all eight sign patterns, compares 48 sample Fourier entries against the trial formulas, and verifies rational polynomial inequalities and the normalized Kerr example. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Chao et al., physical limits](https://arxiv.org/abs/2109.05667), [Mohajan et al., second harmonic](https://arxiv.org/abs/2307.06414) and [Chao, Hammond and Johnson, Raman bounds](https://arxiv.org/abs/2502.09821).
- [Li and Schotland, nonlinear optical theorem](https://arxiv.org/abs/1506.09009). Related nonlinear Helmholtz work consulted for context [here](https://arxiv.org/abs/1911.09557) and [here](https://arxiv.org/abs/2606.13337).
- [Rechtsman and Torquato, bandgap bounds](https://doi.org/10.1103/PhysRevB.80.155126) and [Itin, low contrast at higher bands](https://arxiv.org/abs/2611.32789).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python and NumPy for exploratory quadrature. The final numerical certificates use Python standard-library integer and rational arithmetic.
