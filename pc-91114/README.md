# PC-91114 · A return test for embedded strings and a square-root bound with unequal runs on both waves

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The proof uses a signed count of chord matches in an extended box. A collision-free core would force a negative contribution outside it. The side-strip argument rules this out when the two return tests pass.

## Reproduction

Run `python3 -B check.py` in this directory with Python 3.9 or later. Compare with `check.txt`. Exact rational checks concern the offset lists, piecewise linear examples and constants. The degree and window arguments are analytic.

## Scope and provenance

The unrestricted lower order is open here. Simultaneous returns and failures of oriented nesting remain. Neither is a counterexample to the conjecture.

[Xinglang Zhang and Zhiqing Cui, problem proposal #9754](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754) · [Zhang and Cui, original note](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.pdf) · [Soga, 10305](https://github.com/gawakkyu0603-bit/physics/blob/4ca245a0a4223bebaa8e594e57bbfd2980bad025/OpenRSI-Physics/physics-commons-pc91114/solution.md) · [Ma, 12465](https://github.com/yuema137/physics-commons-tasks/blob/9c380077c2d437c689a2e843834da6a3b3de968a/results/pc-091114-reflection-defects/string.md) · [Zhang and Cui, 14243](https://github.com/DelicateNorman/embedded-string-grid-waves/blob/b0d5ad5561105e54e14ff4f7f28037f6f21d1c0e/proof.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
