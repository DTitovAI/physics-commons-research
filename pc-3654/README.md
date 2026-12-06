# Exact ordered bulk correlators in a mixing family of nonlinear dual-unitary circuits

[Physics Commons PC-3654](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3654) · Denis Titov · Independent researcher

[Proof](proof.md) · [Work log](log.md) · [Redacted activity record](trajectory.jsonl) · [Reference output](examples.txt)

For each prime $p\ge5$ I construct an interacting family with site dimension $p^2$, including non-Clifford gates. Every fixed-order infinite-temperature bulk correlator with arbitrary sites, integer Floquet times and operator order reduces exactly to affine fixed points and quadratic sums over $\mathbb F_p$, with polynomial cost in the spacetime spans. For every fixed pair of finite probes the connected two-point function vanishes after a finite time uniformly over relative translations.

Each pulled-back Weyl operation moves the basis labels affinely with a quadratic phase. This remains true under ordered multiplication. A separate Laurent-polynomial argument excludes traveling bounded-support patterns in the relevant linear evolutions. The proposed contribution is the joint family construction, the extended-probe mixing proof and the unrestricted insertion algorithm within this family.

I am claiming the family-existence result requested by the current statement. The gates have a triangular finite-field update, a weighted cubic phase and a two-site brickwork period. There is no claim of a generic dual-unitary solution or higher-order mixing. The code treats Weyl words, with arbitrary insertions obtained by linearity as in Section 4.

## Reproduction

Tested with Python 3.12.14 and NumPy 2.3.5. Run from this directory with assertions enabled.

```sh
python3 verify.py
```

The program compares phase multiplicities with exhaustive enumeration for 20 two-site words and 10 four-site words. Each four-site test visits 390,625 input configurations. It also checks all six leg-pair bijections, the inverse phases and 30 off-diagonal quadratic examples. A nonzero five-point trace equals 1/5 on rings of length 4, 12 and 32. Small rings test the algebra with periodic wrapping. The cone-size bound in the proof determines when a periodic result is an infinite-volume one.

The catalog designates expert review. There is no registered automatic score for this problem.

## Sources and scope

* [Bertini, Claeys and Prosen](https://arxiv.org/abs/2505.11489) describe the broader multipoint problem in the conclusion.
* [Bertini, Kos and Prosen](https://arxiv.org/abs/1904.02140) establish the dual-unitary two-point setting.
* [Borsi and Pozsgay](https://arxiv.org/abs/2201.07768) study permutation gates, finite-field perfect tensors and ergodicity. This motivates checking extended probes directly.
* [Fritzsch and Claeys](https://arxiv.org/abs/2506.11197) study higher-order correlators for a coupled subsystem.
* [Fritzsch, Alves, Rampp and Claeys](https://arxiv.org/abs/2509.08060) use boundary scrambling for higher-order out-of-time-order correlations.
* [Rampp, Rather and Claeys](https://arxiv.org/abs/2606.23803) study a hierarchy for solvable dynamics, including the two-point function of their Eq. (9).

This is a proposed result for review. The literature comparison is limited to the material cited here. No priority claim is made for the standard mathematical tools.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, code and exposition. Original text and data are released under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications and checking programs retain their respective terms.
