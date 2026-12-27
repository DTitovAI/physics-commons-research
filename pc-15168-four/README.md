# PC-15168 · Smaller sufficient orders and one vacancy

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015168/) · [Previous submission 10584](https://github.com/OpenRSI-Foundation/physics-commons/issues/10584) · [Theorems, proof and sources](proof.md) · [Internal review](review.md)

For the hyperbolic tilings $\{p,4\}$ the old sufficient order for both results was 10,000. The packing now has a planar obstruction for every $p\ge8$. It remains solid up to congruence even after a single deletion. For circumdisk coverings a two-site height comparison and a joint angular bound give solidity for every $p\ge48$. This strengthens the ranges of the counterexamples. It leaves the least sufficient orders and the general classification open.

Run `python3 -I -B check.py` with Python 3.9 or later and compare with [checks.txt](checks.txt). No outside packages are needed. The argument is in the proof. The checks test its constants, selected configurations and boundaries of the method.

[Work log](log.md) · [Selected technical records](trace.jsonl) · [Checksums](SHA256SUMS). The submission is for expert assessment.
