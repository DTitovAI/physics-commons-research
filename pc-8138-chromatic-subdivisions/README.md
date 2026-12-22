# PC-8138 · Chromatic zero exclusion for subdivisions of length at least two at degree four and above, and three at degree three

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8138) · [Main discovery argument](depth.md) · [Centered expansion and a preliminary bound](proof.md)

Let the core have maximum degree $D\ge3$, and replace every edge by an internally disjoint path of length at least three if $D=3$ or at least two if $D\ge4$. The chromatic polynomial of the subdivision has no zeros at $|q-1|\ge D-1$, hence none with $\operatorname{Re}q>D$. There is no bound on the number of vertices.

The lengths are sufficient conditions. Sharpness is open. The unrestricted conjecture and the general degree-three case with paths of length two are outside this result.

## Method

Centering the interaction on each path suppresses bridges. The proof counts contraction and deletion words and compares each bridgeless component with a random open component. Conditioning on the first successful edge test at discovery bounds leaf avoidance. The degree-four calculation treats parallel edges separately.

## Comparison and attribution

[4761](https://github.com/OpenRSI-Foundation/physics-commons/issues/4761) by Qingyun Qian and Huai-Ming Yu gives sufficient minimum path lengths 5, 4, 3 and 2 for $D=3$, $D=4$, $5\le D\le23$ and $D\ge24$, respectively. The new sufficient lengths in those ranges are 3, 2, 2 and 2. This comparison concerns the arbitrary-order result only.

[Scope and review notes](review.md) · [Sokal](https://arxiv.org/abs/math/0503607), [general bounds](https://arxiv.org/abs/2505.04366), [series-parallel graphs](https://arxiv.org/abs/2204.10038).

## Reproduction

Run from this folder.

~~~sh
python3 -IB depth.py
python3 -IB audit.py
python3 -IB check.py
~~~

See [depth-checks.txt](depth-checks.txt) for the rational bounds, [audit.txt](audit.txt) for the 4,678 supports and [checks.txt](checks.txt) for the earlier leaf test. The graph audit also tests 46,314 root and edge-order choices. The induction in the proof supplies the statement for arbitrary order.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
