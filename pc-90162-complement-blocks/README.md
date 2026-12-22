# PC-90162 · Sharp two-sided shadow score for independently mixed complementary pairs

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90162) · [Proof and equality](proof.md) · [Exact tests](exact.txt) · [Additional tests](checks.txt)

For every $k\ge5$, allow an arbitrary independent $U(2)$ on each of the $2^{k-1}$ pairs $\{t,\bar t\}$. The exact maximum is $(3\cdot5^k+3^k-6)/4$ at odd $k$ and $(3\cdot5^k-3^k+2)/4$ at even $k$, with equality conditions in Section 5.

The general unitary question remains open. At eight qubits the 128 independent blocks have sharp score 291329. A Gaussian-integer check also compares the interference identity with transfer sums on four nonuniform samples.

## Method

Separating the two possible output flip masks leaves a determinant term and a weighted zero-flip term. Bounding the remaining autocorrelations in two different orders gives a signed estimate for each Fourier coefficient of the stay probability.

## Comparison and attribution

[Proposal #1833](https://github.com/OpenRSI-Foundation/physics-commons/issues/1833). [Zhang and Cui, #2067](https://github.com/OpenRSI-Foundation/physics-commons/issues/2067) treat one common collective rotation after arbitrary phases and an even-size parity permutation. I adapt their phase autocorrelations and two-site estimate. [Belenky, #3173](https://github.com/OpenRSI-Foundation/physics-commons/issues/3173) treats a different middle-Hadamard family and local questions.

[Scope and review notes](review.md) · [Nie et al., v2](https://arxiv.org/pdf/2610.04621v2) · [Phase estimates of Zhang and Cui](https://github.com/DelicateNorman/pc-90162/blob/c7210b59039a241593bf4609a659d869c5adf838/proof.md)

## Reproduction

Run from this folder.

~~~sh
python3 -B check.py
python3 -B exact.py
~~~

Compare the outputs with [checks.txt](checks.txt) and [exact.txt](exact.txt). The first checks the two-row formula, small direct traces and coefficient signs. The second compares exact 8-qubit values. The proof for all sizes is analytic.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
