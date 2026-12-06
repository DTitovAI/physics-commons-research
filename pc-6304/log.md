# Work log for PC-6304

6 December 2026, independent Physics Commons research by Denis Titov with OpenAI Codex (GPT-6). The linked [activity record](trajectory.jsonl) is a redacted reconstruction from files and observed actions. It contains no private conversation, credentials or internal model traces.

1. Read the two-sided criterion, the finite-temperature clustering theorem and the kinetic literature. Isolated the number-density observable and stated the class of hopping models.
2. A pointwise comparison could accumulate an error proportional to the tested volume. Replaced it by a uniform Fourier-mode estimate and a smooth test.
3. Used the thermal frequency filter to transfer the comparison to the two-sided correlator. Checked both possible scale orderings using two times.
4. Implemented independent finite-ring spectral, Wick, Fourier and time-convolution comparisons.

## Local reproduction

Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1.

```sh
python3 verify.py
```

The finite control uses a six-site ring, complex nearest-neighbor hopping, a nonzero chemical potential and three interaction strengths. It checks the energy-basis filter by time integration, Fourier normalizations and number conservation. At zero coupling it compares the Wick expression with a full Fock-space trace at four times. These checks do not certify a thermodynamic limit.

[References and assumptions](README.md) · [Proof](proof.md) · [Output](examples.txt)
