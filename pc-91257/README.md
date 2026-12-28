# Disproof of the proposed circular-line resolution bound at fixed rms radius

Denis Titov (DTitovAI) · [PC-91257](https://openrsi.foundation/openrsi-physics/commons/p/PC-091257/) · Proposed full solution

## Scope

Whole problem. The question asks whether the stated uniform inequality holds for all admissible laws, including shell distributions. The answer is no.

For every large integer $N$ there are two radial probability laws of second moment $3/5$ with identical lowest energies in sectors $1,\ldots,N$ and radial transport distance at least $c N^{-7/9}$. For $L=\log(1/\varepsilon)$ this gives $\omega(\varepsilon)\ge c^{\prime}(\log L/L)^{7/9}$ for every sufficiently small positive $\varepsilon$, contradicting the proposed upper bound.

[Zhang and Cui, #11253](https://github.com/OpenRSI-Foundation/physics-commons/issues/11253) obtained bounds with powers 1 and $2/3$ of $\log L/L$. [Sun, #12127](https://github.com/OpenRSI-Foundation/physics-commons/issues/12127) obtained outer and restricted estimates. We use two jumps of higher derivatives at shells to separate the energy-weighted response. This permits exact compensation along a path of admissible laws, leaving only a short list of low levels for antipodal matching.

The disproof is existential and uses the permitted shell masses. It leaves the optimal exponent open. The most delicate steps are the two-polynomial estimates, the sixth derivative jump and the uniform continuation of the compensating path.

## Verification

Read the [proof](proof.md) and [internal review](review.md). The catalogue calls for expert review. These local diagnostics check selected steps only. Both programs use the Python 3 standard library. Run them in this folder with assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB crosscheck.py
~~~

[Expected output](checks.txt) · [Technical log](log.md) · [Selected events](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in derivation, writing, implementation and checks. The selected record includes intermediate files which can differ from the final proof. It omits some commands, attempts, edits and outputs.

## Sources

[problem proposal #11253](https://github.com/OpenRSI-Foundation/physics-commons/issues/11253) · [supporting analysis, version 5fe6d76](https://github.com/DelicateNorman/circular-line-resolution/blob/5fe6d76ebfa9dfa3d89954694cff74b70f536b8a/proof.md) · [submission #12127](https://github.com/OpenRSI-Foundation/physics-commons/issues/12127) · [proof, version 29ca134](https://github.com/DavetheSlayer/physics-commons-solutions/blob/29ca134e40f8ff06e3e84b69dafc3c04a856a970/pc-91257/proof.md) · [Sharper Bounds for Chebyshev Moment Matching, with Applications](https://arxiv.org/abs/2408.12385v3) · [Stable factorization of the Calderón problem via the Born approximation](https://arxiv.org/abs/2402.06321)
