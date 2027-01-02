# PC-91695 · A single-batch optimality criterion and finite-error exclusions for fifteen-input Reed–Muller distillation

Denis Titov · [Proof](proof.md) · [Check](check.cpp) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 2–3 give the equivalence, sections 4–6 the reductions and integer certificate, and sections 7–9 a structural criterion, a residual example and a separate small-cap consequence.

## Reproduction

In this folder run "c++ -std=c++17 -O3 -Wall -Wextra -Werror check.cpp -o verify" then "./verify" and compare stdout with check.txt. Use Clang or GCC with signed 128-bit integers and assertions enabled. No third-party libraries are needed. The last line should read "total 5301093920 RM 1 unresolved 0".

## Scope and provenance

[Qingyun Qian, #18640](https://github.com/OpenRSI-Foundation/physics-commons/issues/18640) gives the single-batch quadratic criterion at cap $1/100$ and unrestricted optimality for caps at most $2^{-64}$ at every finite spread. The additional claims here concern the short marked-Pauli test, the checks through residual dimension four, the dimension-five example and the odds bound $t=\delta/(1-\delta)\le2^{-55}$ in §9. The use of Gao, Yuan and Yao N9 in §9 is an external input.

The full one-percent problem remains open for higher residual dimensions without a short marked Pauli. The classification in Gao, Yuan and Yao N9 is used only for the tiny-cap corollary. The finite run checks the inequalities in section 6. All checks here are local.

[Xiaotian Li, problem proposal #16489](https://github.com/OpenRSI-Foundation/physics-commons/issues/16489) · [Yang, S2.1 and S4](https://arxiv.org/abs/2612.45627) · [Gao, Yuan and Yao, Supplement XIV N1, N2 and N9](https://arxiv.org/abs/2612.10263) · [Balada Gaggioli and Mareček, background](https://arxiv.org/abs/2610.31115)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
