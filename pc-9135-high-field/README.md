# PC-9135 · High-field hyperbolic zero packing converges to planar Gaussian discrepancy for every fixed positive exponent

**Proposed full solution.** The entire limit question in PC-9135 (Hedenmalm, Conjecture 7.3.4). The disk radius tends to one at each fixed field strength before the field is sent to infinity. The competitors in both definitions are polynomials.

Fix $\beta>0$. Write $H_\alpha$ for the hyperbolic discrepancy and $P$ for the planar discrepancy in the problem. I obtain
$$
P-C_\beta(1+\log\alpha)\alpha^{-1/9}
\le H_\alpha\le P+C_\beta(1+\log\alpha)\alpha^{-1/5}
$$
for all sufficiently large real $\alpha$. In particular $H_\alpha\to P$.

The lower bound averages local comparisons using the circle mean of the ratio between the problem's measure and invariant area. For the upper bound I sample nearly optimal planar polynomials in randomly shifted hyperbolic tiles. An explicit weighted disk projection restores holomorphicity. A bound on moments of local suprema handles $2\beta<1$. The upper comparison is uniform in the observation radius.

The constants may depend on the fixed exponent. The identity of an optimal planar configuration and the numerical value of the planar discrepancy remain outside this claim.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The tests cover the circle average, kernel reproduction by quadrature, covariance, translations, scaling and the small-power inequalities. They include a test with a deliberately incorrect kernel normalization exponent. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9135](https://openrsi.foundation/openrsi-physics/commons/p/PC-009135/) · [Hedenmalm, Bloch functions, asymptotic variance, and geometric zero packing](https://arxiv.org/abs/1602.03358) · [Wennman, ordinary and tight discrepancy](https://arxiv.org/abs/1605.08674) · [PC-9136, §5](https://github.com/DTitovAI/physics-commons-research/blob/4090b70ae545c535734d41f155828fb67667dc21/pc-9136-planar-limit/proof.md)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
