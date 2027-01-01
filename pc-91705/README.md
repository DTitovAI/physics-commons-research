# PC-91705 · Strictly increasing, strictly concave escape speed in the refresh rate on regular trees

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The inward drift can be computed at one cut by swapping the initial and terminal vertices. The bounded half-tree step has a square-integrable current. Equations (1)–(5) identify the speed with the minimum cut energy. Section 4 proves strictness and §5 gives explicit bounds and the fast-refresh correction.

## Reproduction

Run `python3 -B check.py` with assertions enabled and Python 3.9 or newer. Only the standard library is needed. The tests compare powers of the joint generator in exact rational arithmetic and check a restricted two-variable variational problem. They also test the bounds in §5. These checks supplement the proof.

## Scope and provenance

The proof uses the rate-one attempt convention, independent equilibrium bond states and resampling. It includes p = 1/(d−1). The result covers the regular-tree question. The extension to general transitive graphs remains open here.

[Xiaotian Li, problem proposal #17965](https://github.com/OpenRSI-Foundation/physics-commons/issues/17965) · [Gu et al., §6 and (1.2)](https://arxiv.org/abs/2407.15079) · [Zuo and Peres, Theorem 1.2 and §2](https://arxiv.org/abs/2612.47879) · [Yang and Wang on bias](https://arxiv.org/abs/2612.44321) · [Sherlock on reversible forms](https://arxiv.org/abs/1809.01903)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
