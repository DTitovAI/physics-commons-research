# An inverse-coupling lower bound on diffusive onset in clean one-band lattice fermions

[Physics Commons PC-6304](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6304) · Denis Titov · Independent researcher

[Proof](proof.md) · [Work log](log.md) · [Redacted activity record](trajectory.jsonl) · [Reference output](examples.txt)

At fixed positive temperature and in units $\hbar=k_B=1$, I obtain $\liminf_{\lambda\downarrow0}\lambda\tau_{\rm eq}>0$ for grand canonical spinless lattice fermions with nonconstant one-band finite-range hopping and any fixed finite-range translation-invariant number-conserving interaction. The bound uses only the correlation part of the stated error criterion for the number density and allows arbitrary positive coupling-dependent diffusivity.

The comparison with the ballistic free gas is uniform for density waves and survives spatial testing at any length scale. A test at two widely separated times then rules out a single diffusive scale throughout the window $1\ll t\ll1/\lambda$. This handles even diffusivities tending to zero or infinity without first estimating them.

The theorem assumes the stated diffusive accuracy after onset. It does not prove diffusion, the kinetic $\lambda^{-2}$ scale or universality for all clean systems. The only non-elementary static input is the finite-temperature truncated-correlation estimate in Salmhofer, Theorem 1. Numerical tests are finite-volume controls.

## Reproduction

Tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1. Run from this directory with assertions enabled.

```sh
python3 verify.py
```

The finite control uses a six-site ring, complex nearest-neighbor hopping, a nonzero chemical potential and three interaction strengths. It checks the energy-basis filter by time integration, Fourier normalizations and number conservation. At zero coupling it compares the Wick expression with a full Fock-space trace at four times. These checks do not certify a thermodynamic limit.

The catalog designates expert review. There is no registered automatic score for this problem.

## Sources and scope

* [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) give the two-sided criterion and discuss weak interactions near Eq. (4), property (d).
* [Salmhofer](https://arxiv.org/abs/0809.3517) provides the static estimates in Theorem 1, Eqs. (17)–(20) and the remarks following them.
* [Madsen, Nam, Spohn and Tran](https://arxiv.org/abs/2605.13499) study the kinetic regime for a single-particle two-time function. The observable here is the thermal density fluctuation.

This is a proposed result for review. The literature comparison is limited to the material cited here. No priority claim is made for the standard mathematical tools.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, code and exposition. Original text and data are released under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications and checking programs retain their respective terms.
