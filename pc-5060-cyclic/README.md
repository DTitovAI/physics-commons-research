# PC-5060 · Cyclic and pyramidal central configurations

**Partial result.** For any number of labelled bodies and every fixed list of positive masses, the [proof](proof.md) gives finiteness up to similarity in two classes. All the bodies lie on a circle, or exactly one body lies outside a plane containing the others. The circle center is free to differ from the center of mass. The theorem includes the Newtonian law and all vector kernels $x/|x|^p$ for fixed $p\ge2$.

The central stress at a cyclic configuration has rank $n-3$ and is positive semidefinite. The proof varies support numbers of an auxiliary polygon, then differentiates logarithmic chord lengths. It gives isolation within the cyclic family and excludes convergence from spatial configurations of affine dimension three to a cyclic shape. General planar and spatial finiteness remains open here.

* [Statement, proof and references](proof.md) · [Internal checks and a second derivation](review.md)
* [Technical log](log.md) · [Selected development records](trace.jsonl) · [Checksums](SHA256SUMS)
* [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005060/) · [Generic planar result](https://arxiv.org/abs/2612.21783) · [Centered case](https://mathcs.holycross.edu/~groberts/Papers/UniqueCoCircCC.pdf) · [Pyramid reduction](https://arxiv.org/abs/1812.00200) · [Five-body spectral comparison](https://arxiv.org/abs/2512.00661)

## Reproduction

This is an analytic proof for expert review. No official checking program is specified. Run `python3 -I -B check.py` in this folder with a standard Python 3 installation. Compare with [checks.txt](checks.txt). Tests use exact fractions on a displaced-center family and floating point for regular polygons. The finite tests illustrate the formulas. The theorem relies only on the arguments in [proof.md](proof.md).
