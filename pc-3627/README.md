# PC-3627 · A reduced-state persistence bound and a sharp embedded-chain obstruction for exact quantum scars

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3627) · [Proof](proof.md) · Proposed partial result

A uniform bound on the reduced-state quantum Fisher information of the perturbation inside growing balls gives a volume-uniform lower bound on the first local deviation time. With summable connected correlations this improves the exponent from $1/(d+1)$ to $2/(d+2)$. In a one-dimensional embedded domain-wall band with a fixed defect and a uniform field, I prove a matching example for the elementary $1/2$ exponent along volumes of order $\lambda^{-1/2}$.

The first part holds for any stationary initial state satisfying the stated information condition. The example has a nonthermal exact eigenvector at central energy density. The proof controls a fixed two-site observable, an explicit tolerance and the nonlinear remainder. Even a single fixed site can have integrated linear response growing proportionally to the chain length. It is independent of the surrounding dynamics for any allowed embedding, with no strictly bounded-support conserved operator in a specified family. I have not proved chaos or thermalization of its complementary sector. This leaves the strongest nonintegrable-bulk reading of the question open. The construction concerns a volume-uniform bound and does not interchange the volume and weak-field limits. The code checks finite spin matrices and the resolvent and spectral identities. The general estimates require mathematical review.

## Scope and earlier work

The two main statements have different hypotheses. The longer lifetime requires a fluctuation or information bound uniform even on balls comparable to the whole volume. The example falls outside that bound. It shows exactly where the volume-uniform quantifier matters. It does not equate the first deviation with equilibration.

Lin, Chandran and Motrunich give the baseline locality argument. Mao, Sun and You report a stronger inverse-power scale with exponent 1/d, discuss restricted spectrum-generating algebras in the supplement and motivate a size-independent response bound in part by numerical evidence (supplement around Eqs. I.25–I.31). A finite response integral at a fixed size alone would not imply a uniform constant. Section 3 demonstrates this distinction with a fixed-site field and proves a finite deviation for a uniform field. This says nothing adverse about their specific numerical examples. The static sufficient condition in Section 1 does not need that spectral argument. I use established Lieb–Robinson estimates and the local projection approach to embedding nonthermal states.

Other topics in the repository include [AKLT tower spacings](https://github.com/OpenRSI-Foundation/physics-commons/issues/287) and [a PXP forward-scattering test](https://github.com/OpenRSI-Foundation/physics-commons/issues/117). The question here concerns dynamics following a weak local quench.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Chandran et al., review](https://arxiv.org/abs/2206.11528), [Lin, Chandran and Motrunich, slow thermalization](https://arxiv.org/abs/1910.07669) and [Mao, Sun and You, main result and supplement](https://arxiv.org/pdf/2602.21962#page=14).
- [Shiraishi and Mori, embedding method](https://arxiv.org/abs/1702.08227) and [Yu, Fisher information and variance](https://arxiv.org/abs/1302.5311).
- [Lieb–Robinson review](https://arxiv.org/abs/1004.2086), [local approximation](https://arxiv.org/abs/1103.5663) and [quasi-locality estimates](https://arxiv.org/abs/1810.02428).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python and NumPy for finite checks.
