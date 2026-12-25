# PC-11499 · Finite-pattern probabilities after ARW fixation and recovery of initial information from empty intervals

**Proposed full solution.** The finite-pattern option in every dimension for any iid all-active input of finite positive mean below the fixation threshold. The answer also gives measurable signatures of the input at equal density.

Equations (1)–(5) give each finite pattern by nested convergent sums of finite operations on the input weights, arrow probabilities and sleep parameter. A joint exterior response table is evaluated using the same stacks for every query. In all dimensions a single local pattern provably separates Bernoulli and sufficiently clumped starts at explicit small densities. On the line (8) is a second formula using nonnegative cut weights. If a is the initial vacancy probability and q = 1/(1+lambda), the final law determines max(a,q). For a >= q the nth root of the probability of n consecutive vacancies tends to a. This separates suitable equal-mean starts at every subcritical line density. Initial finite variance is visible through block fluctuations.

The general formula has a prescribed order of summation and no asserted effective truncation rate. The pattern option does not require a decay-length estimate. No recovery of every input law is claimed. Recent preprints are discussed. No frozen benchmark score is requested.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script exhausts 86102 assignments across 804 finite conditional cases, checks joint threshold inversion and 42 no-exit factorizations, and verifies two equal-mean separations. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-11499](https://openrsi.foundation/openrsi-physics/commons/p/PC-011499/) · [Dickman, Rolla and Sidoravicius](https://arxiv.org/abs/0910.2725) · [Rolla](https://arxiv.org/abs/1906.05037) · [Amir and Gurel-Gurevich](https://arxiv.org/abs/0910.3730) · [Johnson and Richey](https://arxiv.org/abs/2510.05514) · [density, shape and relaxation](https://doi.org/10.5281/zenodo.25160414) · [third-moment criterion](https://doi.org/10.5281/zenodo.24363818) · [subcritical cycle variance](https://raw.githubusercontent.com/yspennstate/activated-random-walk-cycle-variance/f0c63bbf1c11dc8b94fdf816b436eec74c392319/main.pdf) · [#5755](https://github.com/OpenRSI-Foundation/physics-commons/issues/5755) · [#5865](https://github.com/OpenRSI-Foundation/physics-commons/issues/5865) · [#6088](https://github.com/OpenRSI-Foundation/physics-commons/issues/6088)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
