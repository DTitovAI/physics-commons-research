# PC-6645 · Two thermodynamic tests for a vanishing entropy derivative at zero temperature, with a sharp power threshold

**Proposed full solution.** Which additional low-temperature response conditions imply that the isothermal volume derivative of entropy tends to zero at a fixed interior specific volume, given a common finite entropy at zero temperature?

In a smooth, stable single-phase Helmholtz chart let $s,p,c_v,K$ denote specific entropy, pressure, constant-volume heat capacity and isothermal bulk modulus. Suppose $c_v\le A T^a$ locally uniformly on a fixed volume interval around $v_*$, with $a>0$. For $b\ge0$ consider either of two mechanical conditions.

* A bound on one side of the stiffness slope, $T\partial_T K/v\le B T^b$ or $T\partial_T K/v\ge-B T^b$ on that interval.
* A bound $|K-K_0|/v\le B T^b$ on the interval together with convexity or concavity of $p(v_*,T)$ at low temperature.

For either test, $a+b>1$ gives
$$
 |s_v(v_*,T)|=|p_T(v_*,T)|=O\!\left(T^{\min\{a,(a+b-1)/2\}}\right).
$$
Both the threshold for a uniform guarantee and the exponent are sharp. Stable extensive systems can have a nonzero limit at equality. Without the shape hypothesis in the second test, the derivative can fail to converge even with arbitrarily high prescribed response powers. The proof uses interior volume secants and, for the second test, two adjacent temperature secants.

This is a full answer to the requested sufficient-conditions question. The extra response assumptions are explicit. The common boundary entropy alone does not imply the derivative limit. Sharpness is for the indicated power classes.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Exact rational second-order calculations check both sides of the threshold and its endpoint. Additional tests cover the Hessian and disjoint supports in the example without a shape constraint. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-6645](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6645) · [Lieb and Yngvason, thermodynamic framework](https://arxiv.org/abs/cond-mat/9708200) · [Wreszinski and Abdalla, Theorem 1.1](https://arxiv.org/pdf/0710.4918#page=6)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
