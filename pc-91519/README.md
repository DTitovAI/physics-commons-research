# PC-91519 · Second-order thermal conversion of coherent pure qubits and a strict gap below the general converse

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91519 · What is the second-order thermal conversion rate between coherent pure qubits when free energy is limiting?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91519) · [Proposal #15277](https://github.com/OpenRSI-Foundation/physics-commons/issues/15277) · [Yamanouchi and Shiraishi](https://arxiv.org/abs/2611.08974) · [Lipka-Bartosik et al.](https://arxiv.org/abs/2303.05524) · [Mitsuhashi and Tajima on nonstationary targets](https://arxiv.org/abs/2612.30382) · [Yamanouchi, Ishii and Shiraishi](https://arxiv.org/abs/2612.30030) · [Mitsuhashi and Tajima on first order](https://arxiv.org/abs/2612.30361)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

The limit exists and equals $\beta s_\epsilon/D_q$. Write $a,b$ for square roots of centered Gaussian densities of variances $V_p$ and $R V_q$. The parameter $s_\epsilon$ is the unique real root of
$$
\sup_{v\ge0,\ \|v\|_2\le1}\left(\langle b,v\rangle^2-
\sup_{\mu\in\mathcal P([s,\infty))}\left[\int a(x)\sqrt{(\mu*v^2)(x)}\,dx\right]^2\right)=\epsilon.
$$
The proof gives finite approximations with error control. An energy-shift optimization bounds trace distance in both directions, using finite Gibbs baths for attainability. Cell averaging gives the limiting formula. A Gaussian rotation proves strict increase. A two-interval test then shows that the limit is strictly below the second-order upper bound quoted in the question for every allowed choice of parameters.

## Relation to prior work

The proposal cites the first-order rate and the second-order converse. The matching thermal construction in the dichotomy paper assumes a stationary target. Here both states have coherence. I found no previous solution submission to this question in the records searched.

No extra clock, catalyst or work supply is used. Large finite baths are allowed. The equality case of the variance constraint and the optimal rate under unrestricted Gibbs-preserving maps are outside the claim. The shared waste labels in Section 3 and strict inversion in Section 5 deserve particular scrutiny.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 with NumPy (tested with 2.3.5). Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The local checks cover inverse signs, waste counts in 15 energy shells, preservation of off-diagonal terms, trace distance, 360 fractional-shift comparisons and three Gaussian rotations. The worked example gives an error-gap term of about 0.00006026. These are diagnostics for an analytic proof. The catalogue lists expert review and provides no automatic checker.
