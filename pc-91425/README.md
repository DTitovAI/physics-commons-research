# PC-91425 · Invisible hull changes in any nine longitudinal modes and an obstruction at rank four

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91425 · What is the minimum rank of a hull change invisible to wave resistance at all speeds?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91425) · [Proposal #14106](https://github.com/OpenRSI-Foundation/physics-commons/issues/14106) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/wigley-wave-twins/blob/31bc86e72b9dac8131354ee0677c97ce49fde086/proof.md)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

For any nine independent admissible longitudinal profiles of degree at most $2d$, their span admits a nonzero change invisible at every speed, of rank at most nine and depth degree at most $30d+51$, with infinitely many independent changes if the depth degree is unrestricted. At rank four, mixed-parity vanishing orders at $x=1$ must form two adjacent even-odd pairs with matched leading corner jets. This excludes all nonzero changes of longitudinal degree at most ten without any depth cutoff.

## Relation to prior work

Zhang and Cui obtained the range 4 to 9, an example at degrees (20,79) and uniqueness up to scale in that box. I allow any nine admissible longitudinal profiles and derive an additional necessary condition at rank four using their endpoint tests.

The global minimum remains between 4 and 9. The new construction gives a lower bound on the dimension of a linear space and does not improve the special low-degree example. Please check the injectivity argument in §3 and the simultaneous mixed-phase onset in §4.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with its standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

Exact arithmetic checks the dimension count, the transform product coefficients and longitudinal pivots. Among 36,100 test sets of four orders with two of each parity, 171 pass the necessary ratio test. These are checks of the argument, with no inference of existence from a surviving pivot set. The catalogue lists expert review and provides no automatic checker.
