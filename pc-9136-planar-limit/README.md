# PC-9136 · The planar Gaussian discrepancy is the large-degree limit on every compact Riemann surface for each positive exponent

**Proposed full solution.** For every closed connected compact Riemann surface in the question and every fixed exponent $\beta>0$, does optimal Green discrepancy converge to the planar Gaussian polynomial discrepancy?

Yes. Write $C_n$ for the compact infimum, $P_R$ for the polynomial infimum on the disk of radius $R$, $P=\liminf_{R\to\infty}P_R$ and $\alpha=\min(1,\beta)$. The proposed bounds for fixed geometry and exponent are
$$|C_n-P|\le C n^{-\alpha/24},\qquad 0\le P-P_R\le C R^{-\alpha/3}$$
for large $n,R$. In particular $P=\sup_{R>0}P_R$ is an ordinary planar limit. The lower bound averages local disk tests over the surface. The upper bound samples translated pieces of a single almost optimal disk polynomial in coordinate squares with a buffer. Exponentially localized corrections give a global holomorphic section of degree $n$ and control its $2\beta$ moment even below power one.

The claim includes every fixed positive exponent and smooth positive probability area in the conformal class. No explicit value for the planar density or optimal lattice is asserted. PC-11582 is a companion result on a different functional. Neither proof assumes the other.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

This checks translated polynomial identities, round chart measures, exact one-point sphere values, power-sum inequalities including exponents below one, rate balances and disk normalization. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-9136](https://openrsi.foundation/openrsi-physics/commons/p/PC-009136/) · [Hedenmalm, Definition 7.1.1 and Conjecture 8.2.3](https://arxiv.org/abs/1602.03358) · [Wennman](https://arxiv.org/abs/1605.08674) · [Etayo, Hedenmalm and Ortega-Cerdà](https://arxiv.org/abs/2507.20303) · [Hedenmalm and Xie on Green packing](https://arxiv.org/abs/2610.14990) · [PC-12332, §2](https://github.com/DTitovAI/physics-commons-research/blob/310c05f6525b6dc313ccbe29b50aba79c46973e5/pc-12332-green-covering/proof.md)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
