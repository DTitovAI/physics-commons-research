# PC-90318 · Every vertex of an odd flat noncycle must have codegree at least six with another vertex

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090318/) · [Proof](proof.md) · [Internal review](review.md)

A structural exclusion for Majid’s Conjecture 4.7 at unrestricted order and degree, including graphs with triangles. The high-codegree case remains open.

In an odd-order candidate, every x must admit a distinct b with at least six common neighbours. Every edge must lie on strictly more than r−1 simple four-cycles in degree r. In fact, for each positive t the total over all vertices of t-subsets of their neighbours whose pairs have codegree two is even, for either order parity.

Transport selected cliques of pairs of codegree two. Cut incidence forces transport to preserve those cliques. A codegree cap of four at one vertex propagates globally and gives an odd number of nonempty cliques at each vertex, contradicting odd order.

[Proposal #3002](https://github.com/OpenRSI-Foundation/physics-commons/issues/3002) by Zhang and Cui includes an argument for degree eight. I use its five-set observation and its forward propagation at a minimal edge. The order bounds in [#3122](https://github.com/OpenRSI-Foundation/physics-commons/issues/3122), [#3250](https://github.com/OpenRSI-Foundation/physics-commons/issues/3250), [#3368](https://github.com/OpenRSI-Foundation/physics-commons/issues/3368) and [#4025](https://github.com/OpenRSI-Foundation/physics-commons/issues/4025) reach 69. The proof uses the two-star cuts developed in particular by Zhang and Cui in #3368. It extends Majid’s cube argument to selected subsets at each vertex.

[Majid, §4](https://arxiv.org/abs/2611.39915v2) · [Zhang and Cui, degree eight](https://github.com/DelicateNorman/flat-binary-graphs/blob/855960c0b658ea18e6a942ea83bd73af09932208/proof.pdf) · [Zhang and Cui, parity cuts](https://github.com/DelicateNorman/pc-90318/blob/f46c295248a76f7a31fe349a380bed0426df63a0/bounds/proof.pdf) · [Two-star cuts](https://github.com/DelicateNorman/pc-90318-cut67/blob/fb17eaea6524bebaa60f9182e5d5238c7302dbe6/proof.pdf) · [Polikarpova, order 63](https://github.com/polioyster-ux/PC-90318) · [Order 69](https://github.com/polioyster-ux/PC-90318-Lean69/blob/c440b44be1593ebd2dc9d5409c35b9ab74264140/Article.pdf)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Checked the two tests directly on 12 even-order graphs, enumerated the selected states and their components, and used two failing controls.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
