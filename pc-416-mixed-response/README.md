# PC-416 · Sharp mixed-rate response bounds and the cost of allowing memory in a signed current

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000416/) · [Proof](proof.md) · [Internal review](review.md)

Universal ceilings on finite-time response precision for fixed preparation, static log-rate changes and a fixed Hamiltonian, under adjoint-pair local detailed balance. I address kinetic, affinity-changing and mixed perturbations, with the observation restrictions stated separately. The full-solution claim concerns these universal resource bounds, allowing arbitrary physical rate scales and no prescribed mixing gap.

Let $A$ be activity, $\Sigma$ total entropy production and $2z(x)\operatorname{artanh}z(x)=x$ with $z\ge0$. Normalize the largest absolute physical log-rate slope to one. For deterministic signed pair counts with $|w_+-w_-|/2\le D\le1$ the exact universal ceiling is $A[D+(1-D)z(\Sigma/A)]^2$. Equations (1) and (2) give sharp refinements with specified traffic by slope group or with the traffic-weighted mean of the slope difference fixed. Stationary rings attain them. Even with equal kinetic slopes the ceiling rises to the full $A$ for predictable signed gains with a five-state counter, at every prescribed entropy including zero. Separate sharpness results cover whole-record odd readouts under fixed-apparatus reversal and unrestricted linear homodyne detection. The unrestricted log-rate gradient ceiling is $A$.

Split each pair into common and opposite slopes. Use concavity in entropy per unit traffic and convexity in the opposite slope to allocate entropy optimally. Reconstruct a compensated event count in a rare active sector and take a primitive limit at fixed resources.

[Submission 76](https://github.com/OpenRSI-Foundation/physics-commons/issues/76) gives the paired projection and homodyne violations. [Schöpke, 210](https://github.com/OpenRSI-Foundation/physics-commons/issues/210) gives the sharp tied-kinetic formula, ring example and receiver extensions. [Asagiri, 1110 in the catalogue](https://openrsi.foundation/openrsi-physics/commons/p/PC-000416/) treats a two-bin parity-selected mixer. For 1110 I compared the saved public issue text and listing only. The linked proof was unavailable.

[Kwon et al.](https://arxiv.org/abs/2411.18108) · [Vu](https://arxiv.org/abs/2411.19546) · [Liu and Gu](https://arxiv.org/abs/2501.04895) · [Prior proof release](https://github.com/gaiapunk/pc416-proof-materials/releases/tag/pc416)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks two-ring allocations, the five-state counter via joint generators, the effect of a finite connecting rate, the orientation of successive detections, the odd-score formula and a homodyne control.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
