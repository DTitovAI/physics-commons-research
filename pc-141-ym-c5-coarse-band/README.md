# YM-C5 · Reading and reproducing this submission

[Theorem and proof index](proof.md) · [Internal checks](audit.md) · [Selected technical record](log.md)

The scope is a partial result for [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), specifically the [neutral time spectrum in weakly coupled 4D SU(3)](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/). The model, limit and normalizations are specified in section 1. In section 5 a spectral interval refers to the lattice Hamiltonian at fixed coupling.

## Comparison with earlier work

* **Direct predecessor.** [Huai-Ming Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), [pinned proof](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C5/proof.md). We use Yu's charge-sector setting, periodic reconstruction, local injectivity and plaquette estimates, staggered square trial architecture, middle eigenvalue and norm, finite-direction response, exterior residual and stationary subtraction. That proof already gives infinite rank in both signs at $2^{125}b^{-1/3}$ for $b\ge 2^{375}$ and a density guarantee on at least $63/64$ of each coarse torus, jointly $31/32$. The present contribution is an asymptotic $O(b^{-1/2})$ cutoff and domination of full coarse Haar in each sign. The grids are compared in section 5.3. We give no optimized constants.
* **One-step estimates.** [Bo Chen, issue 4258](https://github.com/OpenRSI-Foundation/physics-commons/issues/4258), [Supplement E](https://raw.githubusercontent.com/bochencs/pc141-ym-c7-so3-perimeter-bound-slice-exponents/2b1bc91438e31e8df2881c4996d8448f3a98eb3e/PROOF.md), and Yu's section 2.3 are antecedents of the crossing-form argument. Our Gaussian variance representation handles the nonlinear scalar before integration and gives a direct superposition bound. [Jinbo Zhang, issue 4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243) and Chen address center-neutral representations. The defining SU(3) loop used in section 2 is nontrivial on the center. An area term is allowed in our upper estimate for the negative logarithm.
* **Related Wilson loop questions.** [Yu, issue 4731](https://github.com/OpenRSI-Foundation/physics-commons/issues/4731) concerns three-dimensional SU(2) in free boxes. [Yu, issue 4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733) addresses Creutz ratios and additional hypotheses for force extraction. [Hyungyu Kim, issue 6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377) studies oppositely oriented winding lines and Coulomb asymptotics. We make no Coulomb coefficient claim. [Yu, issue 4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594) controls a fixed SU(2) plaquette. Our trials grow with $b$ and give no overlap bound for a fixed plaquette.
* **Earlier work of the submitter.** [Issue 6471](https://github.com/OpenRSI-Foundation/physics-commons/issues/6471) treats center characters and physical strides in finite boxes. Section 5.4 adapts a local ratio diagnostic. The two signs here concern charge conjugation and the order of limits is different.
* **Problem context.** [Chatterjee, section 5](https://arxiv.org/pdf/1803.01950) motivates the unrenormalized area-only test in section 2.5. [Faria da Veiga and O'Carroll, equations 26–30](https://arxiv.org/pdf/2509.03513v2) discuss the charge split. [Shen, Zhu and Zhu](https://arxiv.org/pdf/2204.12737) concern strong coupling. The regulated Hamiltonian criteria of [Gauvin](https://arxiv.org/pdf/2503.15539v3) are distinct from a proof in the direct periodic Wilson limit. These are context sources. No claimed solution of the continuum problem is used. The literature comparison is limited and no priority is asserted for individual ingredients or the continuum corollary.

## Local checks

From this directory, use Python 3 with the standard library and assertions enabled.

~~~sh
python3 -I -B paths.py
python3 -I -B frame.py
python3 -I -B band.py
~~~

Compare with [saved outputs](check_output.txt). The files [trace.jsonl](trace.jsonl) and [SHA256SUMS](SHA256SUMS) record selected runs and file hashes. The checks test finite identities and geometry. Infinite-volume estimates require proof review. No official program or independent expert verdict is supplied. Text and data are provided under CC BY 4.0 and code under Apache-2.0.
