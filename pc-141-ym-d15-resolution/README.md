# How many traceless stress probes remain distinguishable?

**Conditional partial result for [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/), [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/).** This is a separate strengthening of [submission 6837](https://github.com/OpenRSI-Foundation/physics-commons/issues/6837). The earlier estimate was on each fixed finite test space.

For traceless symmetrized gradients on a fixed box separated from time zero, the positive eigenvalues of the leading reflected trace form in the stress-test norm decay as $\exp[-\Theta(j^{1/4})]$. This two-sided estimate for the stated kernel is unconditional. A lattice of smooth packets realizes the lower rate for every linear combination. The normalized resolution count is of order $\log^4(1/\epsilon)$.

For the interacting stress the same count holds above the uniform error scale under conservation and the stated separated short-distance expansion on one selected hierarchy. Neither that input for a Wilson family, field identification, nor a mass gap is proved. The count is of independent smearings at a given resolution.

See [proof and sources](proof.md), [internal review](review.md), [technical record](log.md) and [exact arithmetic checks](check.py). Run `python3 -I -B check.py` and compare [output](checks.txt). Only the Python standard library is used. Independent review is requested.
