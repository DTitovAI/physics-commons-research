# PC-91043 · Upper contact clusters are finitely many intervals or points, with zero load density at every endpoint

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The result constrains infinite positive-contact sets in the inverted limiting problem. It leaves the original universal identification question open.

## Reproduction

Run `python3 -B check.py` in this folder with assertions enabled. Only the Python standard library is used. It tests the angular series against direct integration, ordered signs, convexity and the scale factors in the induction.

## Scope and provenance

Partial result. The order-five integral is bounded above by 3. Strict slack gives local saturation by a shrinking-strip commutator argument. At equality the estimate loses its coercive coefficient. I neither exclude these endpoints nor construct distinct optimal limits. The numerical checks test the angular kernel and the dyadic bookkeeping only.

[Xinglang Zhang and Zhiqing Cui, problem proposal #9335](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) · [Farkas, Bartels, Unger and Wolf, Frictional coupling between sliding and spinning motion](https://arxiv.org/abs/physics/0210024) · [Zhang and Cui](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf) · [Soga](https://github.com/gawakkyu0603-bit/physics/tree/5539df5417acefb7dc1f9ba365c5f66ce77fe2fe/OpenRSI-Physics/physics-commons-pc91043) · [Ma](https://github.com/yuema137/physics-commons-tasks/blob/9423f8259418615e1ab459d0fb5e394cbe4b6366/results/pc-091043-moving-annuli/moving-annuli.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
