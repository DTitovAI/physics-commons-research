# PC-3407 · Mixing of nonlinear quantum filters under persistent noise and a strict stationary cooling law

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3407) · [Proof](proof.md) · Proposed full solution

For finite-dimensional diffusive quantum feedback I give sufficient conditions for a unique invariant law, explicit trace-cost Wasserstein mixing estimates for the plant and the matched plant-observer pair, and stationary leakage bounds. An unobserved transition floor $\alpha$ on orthogonal states and a control Lipschitz constant $L<\alpha$ suffice under the channel assumptions of Theorem 1. A second estimate is uniform in the observed operators if $2L/(d\alpha)+2L/(\alpha-L)<1$ and the additional recorded-rotation feedback is absent.

For a persistently excited qubit with rates $a$ up and $b+Kz$ down, where $z$ is the estimated excited population, I obtain mixing for every $K\ge 0$. At $K>0$ stationary mean leakage decreases strictly with measurement strength $D$ towards $a/(a+b+K)$, with an explicit leading $\log(D)/D$ correction. The two first-passage laws have quantitative mean and Laplace-transform bounds. At $a=b=1,K=4$ the stationary leakage is about $0.300822465$ at $D=1$ and $0.199134151$ at $D=100$, with limit $1/6$.

The full-solution claim refers to the request for verifiable sufficient hypotheses. It does not assert ergodicity for every feedback law or solve optimal control. The observer uses the true model and the same measurement record. Sections 2–4 separate stability on one record from mixing across different physical record laws. The explicit two-basin estimates apply to the qubit in Section 6. They concern threshold crossings, which include short spikes. The zero-feedback thermal limit has prior treatments. The proposed contributions include the quantitative change of law with feedback, the uniform estimate, strict ordering at positive gain and finite-strength passage bounds. Numerical tests are consistency checks.

## Scope and earlier work

The review on p. 40 describes the extension from uncontrolled trajectories to nonlinear feedback as open. Its broader discussion also concerns optimization over controllers, which PC-3407 does not require. Use (2) as the transition and sensitivity tests, (3)–(5) for the rates, Section 5 for a subspace calculation and Sections 6–7 for the explicit strongly measured model. The verification file distinguishes a discrete instrument consistency test from the continuous-time proof.

The classical projective contraction, its quantum trace-norm comparison, the linear filter and the thermal strong-measurement limits have precedents listed below. For a different initial observer the law of the measurement record generally changes. The new estimates proposed here address both that change and the control mismatch. The strength-uniform proof in Section 4 uses an affine comparison only on the second time block. The qubit model has a separate proof that does not impose the small feedback condition.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Liang, Zhang, Guo and Dong, review, p. 40](https://arxiv.org/pdf/2609.06111#page=40) and [Bouten, van Handel and James, quantum filtering](https://arxiv.org/abs/math/0601741).
- [Reeb, Kastoryano and Wolf, projective metric](https://arxiv.org/abs/1102.5170), [Cohen and Fausti, Wonham filters](https://arxiv.org/abs/2305.02256) and [Canonne, KL and total variation](https://arxiv.org/abs/2202.07198).
- [Benoist et al., invariant laws of quantum trajectories](https://arxiv.org/abs/1907.08485), [Amini et al., imperfect measurements](https://arxiv.org/abs/2512.05770) and [Zhen et al., ergodicity and stationary response](https://arxiv.org/abs/2606.13470).
- [Bauer and Bernard, thermal qubit](https://arxiv.org/abs/1308.0793) and [Bernardin et al., strong-noise spikes](https://arxiv.org/abs/2211.02032).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and tests. Python, NumPy and a separate JavaScript quadrature check.
