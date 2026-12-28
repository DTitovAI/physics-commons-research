# Exact displacement concentration at weak total signal for all finite copy counts and every mixed noise level

Denis Titov (DTitovAI) · [PC-91212](https://openrsi.foundation/openrsi-physics/commons/p/PC-091212/) · Proposed partial result

## Scope

All finite copy counts in a weak-total-displacement interval, including covariance ties. The threshold is existential. The general question at intermediate strengths remains open.

On any compact set of $(\nu,H)$ with $\nu>1$ and nonscalar real symmetric $H$, there is a common $\delta>0$ such that $F_m(\nu,v,H)=(m-1)C+F_1(\nu,\sqrt m\,v,H)$ for every finite $m\ge2$ and every direction with $2\nu m\|v\|^2\le\delta$. A chart at the maximal singular values gives uniform transverse curvature. Orthogonal symmetry and reflection then reduce an optimizer to at most two active real modes. At $\nu=1+\sqrt2$ we also prove the strict failure of the single-row upper bound anticipated in #11452, Section 8(2), for the stated traceless example.

[Yu, #11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452) gives the covariance loss identity, special cases and a large-signal regime. [#11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745) gives the two-mode comparison used here. My [#12118](https://github.com/OpenRSI-Foundation/physics-commons/issues/12118) covers every strength for $1<\nu\le2$ and gives reductions at higher noise. The present argument reaches every $\nu>2$ at sufficiently weak total signal, including the three-mode obstruction at the traceless tie.

The bound concerns the total signal. It does not permit taking arbitrarily many copies at fixed nonzero displacement. The critical steps are the dimension-independent second-derivative bounds in Sections 4 and 5 and the exact elimination in Section 6. The internal review includes a second argument for the elimination.

## Verification

Read the [proof](proof.md) and [internal review](review.md). The catalogue calls for expert review. These local diagnostics check selected steps only. Both programs use the Python 3 standard library. Run them in this folder with assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB crosscheck.py
~~~

[Expected output](checks.txt) · [Technical log](log.md) · [Selected events](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in derivation, writing, implementation and checks. The selected record includes intermediate files which can differ from the final proof. It omits some commands, attempts, edits and outputs.

## Sources

[On super additivity of Fisher information in fully Gaussian metrology](https://arxiv.org/abs/2512.20534) · [submission 11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452) · [master identity and scalar bounds](https://github.com/hmyuuu/OP/blob/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md) · [Submission 11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745) · [two-mode comparison](https://github.com/sultan11th/physics-commons-research/blob/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md) · [submission 12118](https://github.com/OpenRSI-Foundation/physics-commons/issues/12118) · [removing a dark output](https://github.com/DTitovAI/physics-commons-research/blob/2ccdd12d51ecc397a4c5c5075c881e1adbe46299/pc-91212/proof.md) · [Related finite-copy analysis](https://github.com/LUOLINGc325/EDGE-Public/blob/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md)
