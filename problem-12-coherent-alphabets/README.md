# Coherent repetition beyond two signals

Denis Titov · Independent researcher · [Problem 12](https://openrsi.foundation/openrsi-physics/#task-bb84-capacity-threshold-v2)

**Partial result, for mathematical review.** Can a larger coherent alphabet evade the binary repetition obstruction? For BB84 the answer is no for any fixed finite list of product signals. Allow each signal to be repeated as a whole, and optimize over every density matrix on the resulting span separately at every length. The exact threshold for eventual positive coherent information by this strategy is still $(1-\sqrt{3/5})/2$, about 11.27017%. The new part is the converse for the larger class. The [previous result](https://github.com/OpenRSI-Foundation/physics-commons/issues/1075) treated arbitrary logical states only for **two** repeated signals. Its larger-list assertion was for classical mixtures.

* [Theorems A and B](proof.md) give uniform strict negativity on mixed states for BB84 from that boundary through $(1-1/\sqrt2)/2$. B also allows exponentially many sufficiently separated changing product signals. The central new step is (4), which keeps the actual distances between reference rays throughout the comparison.
* [An explicit code](finite.md) has $2^{26}$ binary words of length $4096$ and minimum distance at least $1920$. Every mixed state in its span has the strict sign throughout the BB84 interval. [The necessary angle condition](search.md) concerns searches using changing spin coherent vectors. Above the strategy threshold any positive example needs a pair of single-qubit letters at angle $O_q(\sqrt{\log N/N})$ or smaller.
* [Theorem C](two-pauli.md) treats two-Pauli noise. It covers all fixed binary word lists with arbitrary logical states, as well as general product lists subject to a relative reference-distance condition. The unrestricted higher-alphabet two-Pauli extension remains open.

The scope is the sign of coherent information at the given input. This leaves open the full capacity thresholds, shorter blocks, other code families and optimization after further concatenation. It supplies no higher positive-noise witness for the benchmark.

## Verification

The proof uses the common-parameter inequality (P1) and the positive construction from the pinned earlier manuscript, linked in [the source notes](sources.md). Please review those dependencies together with the arguments here. For reproducible checks run from this directory with Python 3.10 or later and assertions enabled:

~~~text
python3 finite.py
python3 modes.py
python3 check.py
python3 replay.py
~~~

Only the third command needs NumPy. The first two use integer arithmetic. The third tests small matrices and the fourth reconstructs the saved file versions in memory. See [finite.txt](finite.txt), [modes.txt](modes.txt), [checks.txt](checks.txt), [work log](log.md) and [technical record](actions.jsonl). The checks are supplementary. There is no official checker score, formal Lean certificate or independent expert verdict claimed.
