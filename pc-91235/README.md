# Half-space free-energy differences at the minimum allowed moment budget

**[PC-91235](https://openrsi.foundation/openrsi-physics/commons/p/PC-091235/) · Full negative answer in a restricted class.**

For $d=\Theta(n16^k)$, $L=C_*n$ and $M=2d$, exact first-order queries can require $\exp(\Omega(nk))$ calls for additive error $1/10$ and success probability $3/4$. Take $k=\lfloor\log_{16}\log n\rfloor$ to contradict the proposed bound. The construction has a common known partition function and a unique known global minimizer, and permits the oracle to return all derivatives. The OU Hessian estimate holds for every time and observation. The dimension and smoothness parameter both grow.

Read **[Section 7](proof.md)** for this theorem. It develops the periodic construction of [Polikarpova, issue 12069](https://github.com/OpenRSI-Foundation/physics-commons/issues/12069), who already gave a negative answer. Her [pinned article](https://github.com/polioyster-ux/PC-91235/blob/14c992891cab70afca6965f7312e865815f78d0f/Article.tex) gives a budget of order $n^3 16^k$ at active dimension $n$. We normalize each factor under a Gaussian, control the perturbation on an auxiliary shell and fix its mass exactly. At the minimum budget, the required dimension in this construction is of order $n16^k$.

[Sections 1–6](proof.md) give a different method in a larger moment regime. They use a tree with hidden choices and a stopped comparison for adaptive queries. We do not claim priority for the original sign or a sharp complexity formula.

## Sources and checks

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10980) · [Related upper bound, Theorem 1](https://arxiv.org/html/2507.11236v4) · [Larger sampling class](https://arxiv.org/abs/2502.06200)

[Internal audit](review.md) · [Technical log](log.md) · [Selected events](trace.jsonl) · [File digests](SHA256SUMS)

Run the following in this directory using standard-library Python 3.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first program checks the finite search comparison. The second covers the coupled scores, Gaussian curvature, periodization, individual factor normalizations and common mass. Compare [expected output](checks.txt). The card specifies expert verification. These internal checks do not certify the asymptotic proof.
