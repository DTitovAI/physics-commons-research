# An all-time plaquette estimate at fixed coupling

Denis Titov (DTitovAI) · Independent researcher

**Partial result for [PC-141, YM-C6](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C6/).** On the four-dimensional SU(2) Wilson lattice, assume a bounded variance per squared coefficient for the scalar sum of the six averaged face types, and diagonal reflection positivity and symmetry for plaquette one- and two-point data. Then the connected covariance of a single spatial face satisfies
$$
 \sum_{t\ge1}t^3 C_b(t)<\infty .
$$
This gives an inverse fourth spectral moment and $o(t^{-4})$ decay. It allows spectral weight arbitrarily close to zero energy.

The scalar input is obtained along selected ordinary periodic limits at almost every coupling. For cubic limits a matching tilted sequence for the plaquette data of one coordinate pair suffices for the diagonal input, as detailed in Section 3. The required matching is unproved at weak coupling. Positivity of the plaquette mass, YM-C6 and the full Yang–Mills problem remain open.

- [Proof and scope](proof.md) with the axial calculation, orientation estimate, summation and two examples.
- [Internal review](review.md) and [work log](log.md).
- [Finite checks](check.py) and [recorded output](checks.txt). Use Python 3.9 or later with assertions enabled. Run `python3 -I -B check.py`.
- [Selected technical events](trace.jsonl) and [file checksums](SHA256SUMS).

No numerical evidence for a positive mass is inferred from these checks. The earlier work [#6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489) concerns a joint large-coupling and large-time window.
