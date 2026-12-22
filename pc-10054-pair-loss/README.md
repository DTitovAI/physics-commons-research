# PC-10054 · local information loss and the ordinary quantum Zhang–Yeung inequality

[Proof](proof.md) · [Comparison and scope](review.md) · [Exact checks](check.py) · [Recorded output](checks.txt)

Run `python3 -B check.py` in this directory with the standard library. It expands the identities using formal entropies and checks both examples by integer and rational interval arithmetic. The check does not prove data processing, the strong subadditivity theorem, or the unrestricted four-party inequality. Those first two are standard inputs. The last question remains open here.

The [technical extract](trace.jsonl) contains selected research notes, intermediate work and tests. The entry times are UTC record times. It is not a full transcript. Personal material, unrelated work and some intermediate operations are omitted. The third author of the entropy prover paper is Mario Berta, correcting a name in the initial note. Numerical exploration in the extract is not used for the rigorous test.

Section 5 compares two lower bounds on the same state. A negative lower bound is inconclusive. The additional numerical trial recorded in the extract used NumPy. The file checks.txt was generated using only the Python standard library. The final version supersedes the preliminary comparison recorded during development.

## Result and files

[PC-10054](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10054) asks about four finite-dimensional quantum systems. We bound the Zhang–Yeung slack using losses of pairwise mutual information under two local measurements. One preserved pair per measured party suffices for all extensions by the fourth register. The signed version also works for some positive losses. A genuinely entangled example separates this test from a direct local eigenbasis bound.

[Work log](log.md) · [Scientific sources and comparison](review.md) · [File hashes](SHA256SUMS). The task lists expert evaluation. The local tests are supplementary.
