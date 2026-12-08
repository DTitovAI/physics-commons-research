# PC-1818 · A de Sitter no-go theorem for state-dependent collapse with finite normal transition rates

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1818) · [Proof](proof.md) · Proposed full solution

I prove the no-go alternative on global four-dimensional de Sitter space, including a massive free scalar realization of the field assumptions. For a cyclic, uniquely invariant vacuum, a positive locally finite normal orthogonal transition rate with scalar vacuum covariance must vanish at the vacuum, and selective spacelike order consistency plus preparation regularity then force it to vanish on all admitted rays. This excludes stochastic localization by the specified state-dependent jumps and diffusions under the common-null-set conditions of Section 4, without assuming vacuum stability or a state-independent Kraus law.

The full claim concerns the alternative asking for a no-go theorem under explicit assumptions. Condition (2) is a joint-probability requirement for a selected local outcome and a later test, stronger than equality of distant marginals. Only the spacetime test weight must be linear. The result permits deterministic drift, does not constrain every curved background, and is not a construction or an energy bound. Section 5 also gives a sharp trace-norm obstruction for an individual pointwise rate over the whole boost group. The program checks finite identities only.

## Scope and earlier work

Section 1 lists the hypotheses. Section 2 derives a scalar rate identity from the two spacelike orderings, including the probability of a successful filter. Section 3 treats a smeared operator-valued rate without taking a density at a chosen point. Section 4 distinguishes rates at a frozen preparation from rates on evolving inputs. The free-field example in Section 6 uses a principal-series massive scalar in its de Sitter invariant Fock representation.

The spacetime is globally hyperbolic. Its boosts and local cyclicity are standard inputs, and the flat-space obstruction is due to Myrvold. The proposed contribution is the combination of the vanishing of a covariant, normal vacuum transition measure with the selective test for state-dependent dynamics, including a criterion that justifies the trajectory inference. An extra mediator field or a covariance requirement only on records can change the hypotheses. This does not settle the separate question about general interacting fields on Minkowski spacetime.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Muciño, Okon, Sudarsky and Wiedemann, Section 6.3](https://arxiv.org/html/2608.26474v1#S6.SS3) and [Myrvold, flat-spacetime no-go theorem](https://arxiv.org/abs/1709.03219).
- [Borchers and Buchholz, de Sitter boosts and vacuum properties](https://arxiv.org/pdf/gr-qc/9803036#page=3), [Bros and Moschella, Proposition 5.4](https://arxiv.org/pdf/gr-qc/9511019#page=40) and [Bros, Epstein and Moschella, Theorem 5](https://arxiv.org/pdf/gr-qc/9801099#page=20).
- [Bedingham, an additional mediating field](https://arxiv.org/abs/1003.2774) and [Bedingham, outcome covariance and foliation dependence](https://arxiv.org/abs/1612.09470).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python, rational elimination and NumPy for finite checks.
