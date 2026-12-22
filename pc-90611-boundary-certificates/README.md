# PC-90611 · Sharp logarithmic order for missed boundary events with bounded open witnesses

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090611/) · [Proof](proof.md) · [Internal review](review.md)

A two-sided estimate for each fixed bound on the shortest available open witness on hits, without restrictions on topology, boundary size or shared randomness. General graphs with uncontrolled open path lengths remain open.

Write $T=\log(1/\varepsilon)$, and restrict the supremum to instances where a hit always has an open witness of length at most $k$. For each integer $k\ge1$,
$$
\varepsilon (T/k)^k\le D_k(\varepsilon)\le\min\{1,3\varepsilon[1+16k(1+T)]^k\}.
$$
The exponent of the logarithm is sharp for fixed $k$, even on trees. There is also an explicit conditional long-path error for arbitrary graphs, an extension to independent two-terminal networks, and a composition estimate for independent layers with marks depending on both layers.

Cap the total weight of certificates sharing any subset of required open bits. Each certificate contains a saturated subset. Conditional on that subset being open, a weighted lower-tail inequality controls the completion count and a first moment controls all failed completions. A single reached branch in a large regular tree gives the matching logarithmic power.

[Problem proposed by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4692). The proposal supplies the question. No earlier solution submission to this problem was used.

[Flammant, Conjecture 2.2 and Theorem 2.3](https://arxiv.org/pdf/2609.03492v2#page=3) · [Jorritsma](https://arxiv.org/pdf/2612.12949v1#page=1) · [Janson and Warnke](https://arxiv.org/abs/1406.1248)

## Reproduction

Use Python 3 with assertions enabled in this directory.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact tests covered 1,020 set-system parameter combinations, 512 multigraph configurations with cutoffs, and three tree examples including the five-leaf case in the question.

The tests are supplementary. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
