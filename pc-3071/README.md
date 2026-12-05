# Partial bit erasure with a fixed measurement record

A controller observes a finite, imperfect record and receives a budget on the mean number of jumps of a binary system. With only the final bit error fixed, the heat-minimizing protocol clips every initial conditional probability to one common interval. It can be optimal to leave an entire outcome branch unchanged. With an unbiased bit, measurement error 0.1 and target error 0.3, both branches start moving only above a mean budget of **0.763685880671 jumps**. For an information engine with unchanged marginal, the residual mutual information after optimal feedback has a specific inverse-square asymptote.

[Model, heat formula, constructive rates, activity threshold and literature comparison](proof.md) · [Numerical examples](verification.json) · [Research log](log.md) · [Redacted execution record](trajectory.jsonl)

## Reproduction

Run `python3 verify.py` in this directory using standard Python 3.10 or later. It computes the posterior thresholds, compares six two- and three-record examples with independent endpoint grids, integrates the actual heat flux from the rates and checks the large-budget asymptote. It regenerates `verification.json`. No registered checker is listed for PC-3071. The submitted claims concern classical one-shot feedback with a retained memory. The general quantum problem remains open.
