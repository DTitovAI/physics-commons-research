# A 15.1081% one-way six-state key threshold

This companion to Physics Commons issue 231 gives an achievable noise threshold for ideal single-qubit six-state QKD and a lower bound on the private classical capacity of the qubit depolarizing channel. The argument keeps the correlations between bit and phase errors that full six-state parameter estimation identifies. [BB84 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/231) · [Full proof](proof.md)

- Positive asymptotic one-way key is achieved for every symmetric error $q<0.15108129501078695\ldots$, up to the exact quartic root specified in the proof. For $\Lambda_p(\rho)=(1-p)\rho+pI/2$, private classical capacity is positive for every $p<2q_6=0.30216259002157\ldots$. In the total nonidentity-Pauli convention this corresponds to $3q_6/2=0.22662194251618\ldots$.
- An explicit finite encoder at 15.108% uses an inner length $2^{384}$ and an outer length $2^{38}$. The private rate guaranteed near the bound is extremely small. A simpler repetition-only certificate at 14.833% uses $2^{36}$ raw bits per logical bit, and the 14.7% certificate uses 131,072. [Finite construction](finite.md) · [Computed certificates](verification.json)
- For arbitrary known Pauli noise, the proof gives a sufficient condition expressed by a one-dimensional integral of the conditional error probabilities. The unrestricted optimal private rate, the exact operational threshold, and the channel's unassisted quantum capacity remain open. [Flagged-channel criterion](proof.md#construction-with-arbitrary-pauli-flags)

## Reproduction

Python 3 and python-flint 0.9.0 suffice for the quartic sign bracket and finite estimates. The independent oscillator cross-check also uses NumPy and SciPy.

```sh
python verify.py
python crosscheck.py
```

The first command checks four single-layer finite witnesses and three explicit Gaussian-prior protocols in 256-bit interval arithmetic. The second compares 16 closed-form affinities with scalar quadrature and three unequal two-oscillator examples with direct density matrices. The finite length and entropy estimates are rigorous. The matrix approximations are cross-checks. [Redacted activity record](trajectory.jsonl) · [Research log](log.md)

Kern and Renes obtained at least 14.59% with structured, noisy preprocessing for the six-state protocol. Our construction uses a fresh, private shared bias per inner block, the classical bit-error flag and its conditional quantum phase states. This companion is public research material. The Physics Commons PC-250 checker in issue 231 applies to BB84. [Kern and Renes](https://arxiv.org/abs/0712.1494) · [Guţă and Kahn](https://arxiv.org/abs/quant-ph/0512075) · [Devetak](https://arxiv.org/abs/quant-ph/0304127)

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6). Original text and numerical data are CC BY 4.0. Original code is Apache-2.0.
