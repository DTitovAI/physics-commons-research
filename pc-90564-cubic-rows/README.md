# PC-90564 · Sharp stabilizer purity for independent cubic rows of two ququints

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90564) · [Main theorem and certificate](independent.md) · [Common coefficient proof and equality cases](proof.md)

For $x,z\in\mathbb F_5$ consider $c_{xz}=\sqrt{p_x}e^{i\theta_x}\omega^{C_x z^3+A_x z^2+B_x z}/5$, with $\omega=e^{2\pi i/5}$, $p_x\ge0$, $\sum_xp_x=5$, arbitrary real row phases and arbitrary field coefficients. The minimum of $P$ is exactly $49/625$, with equality requiring uniform weights and a constant cubic coefficient. For nonconstant $C_x$ one has $625P>49+1/20$, and the strict bound $625P>49$ persists under arbitrary normalized complex perturbations of projective sine distance at most $1/8000$.

The magnitudes within each row are equal and the column phases are constrained. The minimum over unrestricted complex states remains unresolved. The two trace examples illustrate attainment of the known proposed value.

## Method

Parseval on the first coordinate retains a variance term. A row-wise quadratic-sum calculation handles a common leading coefficient. For the other profiles symmetry reduces the calculation to 175,000 homogeneous quartics. Integer lower bounds for the polarized forms on subdivided simplices certify the full continuum of weights.

## Comparison and attribution

[Problem proposal 4133](https://github.com/OpenRSI-Foundation/physics-commons/issues/4133). Qingyun Qian and Huai-Ming Yu prove a full-complex stability bound within projective radius $0.09$ of the trace-cubic Clifford orbit in [4852](https://github.com/OpenRSI-Foundation/physics-commons/issues/4852). Here the row weights and the five phase polynomials vary independently under the normalization below. No increase to the radius in 4852 is claimed.

[Scope and review notes](review.md) · [Knipfer et al.](https://arxiv.org/abs/2607.07197), [sparse supports](https://gist.github.com/Smart-turtle/4b0e69a4fc08476f5167f87966df57d0), [projection tests](https://gist.github.com/Magicalliuning/abfa3db86e72842829b1ba5f143d4fc7).

## Reproduction

Run from this folder.

~~~sh
clang++ -std=c++17 -O3 cubic.cpp -o verify-cubic
./verify-cubic
python3 -IB audit.py
python3 -IB check.py
~~~

The integer verifier must report 175000 strict successes in 88879750 nodes, maximum depth 13. Compare against [cubic-checks.txt](cubic-checks.txt), [audit.txt](audit.txt) and [checks.txt](checks.txt). The floating-point Pauli sums are consistency checks only.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
