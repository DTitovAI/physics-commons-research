# Slow stroboscopic heating of canonical lattice bosons

Denis Titov (Independent researcher). Written partial result for [PC-5159](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5159). OpenAI Codex assisted the derivation and checks.

For arbitrary fixed finite upper density, positive inverse temperature, positive repulsion, fixed hopping coefficients and fixed spatial dimension, the proposed estimate makes the energy change per site $O(1/(\Omega(\log\Omega)^{12}))$ through physical time $\Omega/(\log\Omega)^{12}-1$. The dynamical model retains the entire fixed-number sector. The small rate for a corrected local energy and the endpoint cost for the measured energy are distinct terms. A two-site test rules out dropping all endpoint allowance from a pure exponential bound valid from the first period. A uniform exponential lifetime with allowance remains open.

## Read in this order

1. [Statement and closing argument](proof.md), including a frequency-independent range option.
2. [Canonical transfers and corrected moments](moments.md).
3. [Comparison of the true evolution with two auxiliary hopping scales](locality.md).
4. [Shared energy construction and finite remainders](expansion.md).
5. [First-period lower asymptotic](twosite.md).

The PC-5592 companion applies this quantum result and contributes a separate proof on classical rotors. The derivation in this directory stands alone.

## Reproduction and scope

Run with assertions enabled from this directory:

~~~sh
python3 -IB checks.py
python3 -IB sector.py
python3 -IB series.py
~~~

Compare with [checks-output.txt](checks-output.txt), [sector-output.txt](sector-output.txt) and [series-output.txt](series-output.txt). The [sector calculation](sector.py) compares all five Fourier coefficients of the exact three-site operator identity across the taper, including nonzero commutator remainders. The [particle tests](checks.py) include rational identities and a numerical unitary dimer calculation. The [free-word tests](series.py) use rational coefficients through word length 10, with a symmetric schedule for the reversal test. The symmetric test checks algebra and is not a simulation of the cosine drive. In a Mathlib workspace run `lake env lean Transfers.lean` using the [source](Transfers.lean) and versions in [the report](lean-report.json). These eight lemmas concern scalar inequalities, transfers, commutators and the dimer. The full theorem is a written argument. No official benchmark verdict is claimed. See [log](log.md) and [technical trajectory](trace.jsonl).

## Relation to the literature

* [Ho, Mori, Abanin and Dalla Torre](https://arxiv.org/abs/2212.00041), Sections IV and VII, discuss the obstruction caused by unbounded local variables and the need for a rigorous treatment. [Dalla Torre and Dentelski](https://arxiv.org/abs/2005.07207) analyze heating by statistical and semiclassical estimates in interaction regimes. The proposed argument controls an expectation under exact driven quantum evolution.
* [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797) give a bounded-interaction Floquet–Magnus framework. Here a finite Lie expansion is controlled by occupation moments. An extensive operator-norm expansion in the entire sector would lose the required uniformity.
* [Kuwahara, Vu and Saito](https://arxiv.org/abs/2206.14736), in particular equations (18)–(20), discuss boson concentration and truncation. The finite-range commutator estimate used with a larger auxiliary scale is a version of the standard time-dependent [Lieb–Robinson iteration](https://arxiv.org/abs/1810.02428), Section 3. The driven moment correction is used in the forward state of the smaller-scale comparison.
* For related equilibrium bounds see [Tong, Kuwahara and Gong](https://arxiv.org/abs/2411.10759) on high temperature and [Sekine](https://arxiv.org/abs/2608.22362) under a low-activity condition. The transfer proof here works inside the canonical sector directly. It does not claim a new clustering theorem.

This comparison concerns the assumptions and conclusions of the cited works. Scientific priority and correctness require review.
