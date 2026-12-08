# PC-3603 · Two-sided bounds on the field exponent at a lossy compound tip

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3603) · [Proof](proof.md) · Partial result

Write $M=\max(|1+\chi|,1/|1+\chi|)$ and $c=\cos(\arg(1+\chi)/2)$. For $M>1$ the supremum $t_*$ of the local electric-field blow-up exponent satisfies

$$
1-\frac{2}{\pi}\arctan\frac{2c\sqrt M}{M-1}
\le t_*\le
1-\frac{4c}{\pi}\arctan(M^{-1/2}).
$$

The upper estimate covers arbitrary measurable two-phase arrangements with finite local energy and applies also at $M=1$. The construction uses four alternating sectors and up to two extra disks to ensure excitation by the fixed incoming illumination at the fixed period. For $\chi=12+0.1i$ the bracket gives $0.65553227<t_*<0.65553275$. Its endpoints give the same leading high-contrast term for $1-t_*$. The exact optimum at general finite loss and the sample-integrated Raman enhancement remain outside the claim.

## Verification

Run `python3 -I verify.py` with assertions enabled. Only the Python 3.9+ standard library is required. A dyadic interval computation certifies the numbers given the formulas. Floating-point angular and bilinear diagnostics are separate. The proof gives the infinite-dimensional bound and the fixed-illumination argument. The catalogue specifies expert review with no checking program.

[Outputs](verification.txt) · [Log](log.md) · [Selected technical record](trace/README.md)

## Sources

- [Chao, Hammond and Johnson, Sum-of-Squares Bounds on Surface-Enhanced Raman Scattering](https://arxiv.org/abs/2502.09821), especially Sec. 4.3.
- [Piccinini and Spagnolo, planar elliptic regularity](https://www.numdam.org/item/ASNSP_1972_3_26_2_391_0/) and [Ricciardi, A sharp weighted Wirtinger inequality](https://arxiv.org/abs/math/0501044), Theorem 1.
- [Bonnet-Ben Dhia et al., corner modes in sign-changing scattering problems](https://arxiv.org/abs/1511.01932) and [Ammari and Kang, small conductivity inclusions](https://arxiv.org/abs/math-ph/0112023) for related approaches in different settings.
- [PC-1938, issue 350](https://github.com/OpenRSI-Foundation/physics-commons/issues/350) shares a motivating reference but treats a nonlinear power floor and a photonic gap.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with literature search, derivation, verification code and drafting. Independent mathematical review is requested.
