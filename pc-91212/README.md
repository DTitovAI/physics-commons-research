# Exact displacement concentration through noise 2, and removal of a dark mode at every even size

Denis Titov (DTitovAI) · [PC-91212](https://openrsi.foundation/openrsi-physics/commons/p/PC-091212/) · Proposed partial result

## Scope

All finite copy counts for $1<\nu\le2$. For larger noise we prove a recurrence and restrict the possible first failures. General odd sizes above this noise range remain open here.

Write $G_m(u)=F_m(\nu,u/\sqrt m,H)$, so the total displacement derivative is fixed. For every even $m$ and every $\nu>1$, $G_m(u)=G_{m-1}(u)+C$. If a homodyne measurement attains $C$, then $G_m(u)=G_3(u)+(m-3)C$ for all $m\ge3$. For $1<\nu\le2$ we obtain $G_m(u)=G_1(u)+(m-1)C$ at every size. The theorem also gives necessary counts of homodyne parameters at any strict increase when the covariance optimizer is unique.

[Yu, #11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452) gives exact regimes and a large-copy threshold. [#11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745) settles two modes and all copy counts through $\sqrt 3$. We extend its chord argument with an inertia check, a choice of the output to remove, and an estimate of the imaginary parts of the remaining rows.

A preassigned output can fail the Schur sign condition. The proof selects an output, including in the compact pure closure. The even recurrence alone leaves the preceding odd optimum undetermined.

## Verification

Read the [proof](proof.md) and [internal review](review.md). The catalogue calls for expert review. These local diagnostics check selected steps only. Both programs use the Python 3 standard library. Run them in this folder with assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB crosscheck.py
~~~

[Expected output](checks.txt) · [Technical log](log.md) · [Selected events](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in derivation, writing, implementation and checks. The selected record includes intermediate files which can differ from the final proof. It omits some commands, attempts, edits and outputs. Local paths in failed diagnostics are marked as removed.

## Sources

[On super additivity of Fisher information in fully Gaussian metrology](https://arxiv.org/abs/2512.20534) · [#11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452) · [pinned proof](https://github.com/hmyuuu/OP/blob/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md) · [#11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745) · [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md) · [Related rank-one derivation](https://github.com/LUOLINGc325/EDGE-Public/blob/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md)
