# PC-91562 · A simultaneous bound on three roofs, a universal power and cubic regimes

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Write $T=4\det\rho_A$, $L=T-\sum_i C_i^2$ and $R_i$ for the roof omitting partner $i$. For $T>0$ the vector $R/\sqrt T$ has $\ell^\beta$ norm at most one for $\beta=\log 3/\log(3/2)$. Each two-coordinate Euclidean norm is also at most one. This gives $\sum_i R_i^p\le T^{p/2-1} L$ for every $p\ge 2+\beta$, and for $p=3$ when $L/T\le1/9$ or $L/T\ge19/20$. All costs vanish at $T=0$. The universal power bound extends to mixed states with the roof of the focus tangle.

Powers act on the minimized square-root roof. The universal sufficient power on its square is about 2.355. The proposed 1.5 on its square remains open in general. The low-residual case already follows from the maximum estimate. The counterexamples in section 5 concern auxiliary bounds only.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The checks use exact integer, rational and algebraic arithmetic for both endpoints, both contractions in the local obstruction and the three quartics in the Euclidean obstruction. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-91562 · Four-qubit strong monogamy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91562) · [Qian, proof](https://github.com/QingyunQian/OpenProblemHunter/blob/98bbd3901d6c1e664adadc21c9d47e5dfb7bcaac/problems/quantum-information/PC-091562-product-kernel-strong-monogamy/submission/solution.md) · [Parity proof](https://github.com/gitchw/physics-commons-contributions/blob/2af17cffd51a729b284afa3bdcc4952fe476cd8a/pc91562/proof.md) · [CKW](https://arxiv.org/abs/quant-ph/9907047) · [Wootters](https://arxiv.org/abs/quant-ph/9709029) · [Osborne–Verstraete, Eq. (5)](https://arxiv.org/pdf/quant-ph/0502176) · [Regula et al.](https://arxiv.org/abs/1405.3989) · [Regula et al., follow-up](https://arxiv.org/abs/1604.03419) · [Dong et al.](https://arxiv.org/abs/2602.10668)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
