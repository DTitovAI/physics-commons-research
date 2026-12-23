# PC-90046 · Quantitative four-occurrence refined BMV bounds through 16 and at even counts through 24

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090046/) · [Proof](proof.md) · [Internal review](review.md)

The lower comparison for counts (n,4) and (4,n) in every finite complex dimension at the specified n. There is also an all-count corollary when one exponential has at most two spectral values. The unrestricted problem remains open.

For $A\succeq0$, arbitrary Hermitian $B$ and $n\in\{5,6,7,8,9,10,11,12,13,14,15,16,18,20,22,24\}$, in an eigenbasis of $A$,
$$
\mathcal A_{n,4}(A,B)-\operatorname{Tr}((A^{n/4}B)^4)
\ge \frac{\sum_i a_i^{n-4} (\sum_j |B_{ij}|^2(a_j-a_i)^2)^2}{65536\binom{n+3}3}.
$$
Here $a_i$ are the eigenvalues and $\mathcal A$ is the mean word trace. Equality in the comparison with the balanced trace holds exactly for commuting pairs. For exponentials this proves the requested lower bound at both orders of the two counts.

Comparing coefficients at a large endpoint exponent forces entire groups of Gram columns to coincide. After grouping them, integer certificates prove the polynomial identities with a reserved rank-one term. The latter detects noncommutation, including for singular inputs.

[Proposal #846](https://github.com/OpenRSI-Foundation/physics-commons/issues/846), [Zhang and Cui #1203](https://github.com/OpenRSI-Foundation/physics-commons/issues/1203) for three occurrences and [#1409](https://github.com/OpenRSI-Foundation/physics-commons/issues/1409) for a finite-input verifier. I use the four-cycle construction of [Eriksson](https://airr.science/papers/ARR-2026-37N26CAS4X9N6TYD/versions/v1/) and credit the trureturing comparison records through [ten against four](https://www.trureturing.org/research/hagele-2026-refined-bmv-104-all-dimensions/). The main extension relative to these sources is 11 through 16 and 18, 20, 22, 24 against four, with a quantitative remainder.

[Hägele](https://arxiv.org/abs/2611.00129) · [Eriksson on four occurrences](https://airr.science/papers/ARR-2026-37N26CAS4X9N6TYD/versions/v1/) · [trureturing at ten](https://www.trureturing.org/research/hagele-2026-refined-bmv-104-all-dimensions/) · [Lieb–Seiringer](https://arxiv.org/abs/math-ph/0210027) · [Stahl](https://arxiv.org/abs/1107.4875)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run check.py with four-a.json and four-b.json. It verifies all 16 coefficient identities and 64 Gram blocks in integer arithmetic, then tests 96 matrix examples.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
