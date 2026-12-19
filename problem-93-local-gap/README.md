# A quadratic local maximum at success probability 2/27

Partial result for [OpenPhysics Problem 93](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-3photons). The [proof](proof.md) constructs a full circle of exact controlled-sign gates with a third independently detected helper. It gives a uniform, strictly quadratic upper gap transverse to this family and its phases in a neighborhood, allowing arbitrary complex contractions there. The [extension](extension.md) allows any fixed number of additional independently detected helpers. There is no global upper bound at the target here. The known success probability has not increased.

## Verification

Run from this folder. Python 3.9 or later suffices for the exact calculations. The two numerical stress tests require NumPy. The exploratory optimization also uses SciPy.

```sh
python3 -B exact.py --write
cmp test/circuit.json submission/circuit.json
python3 -B stress.py
python3 -B exchange.py
```

With the official gated checker installed separately, pass the absolute submission directory to that program. The submitted data are in [submission/circuit.json](submission/circuit.json). The [original output](check_output.txt) is L2 and 30 points for that circuit. The continuous theorem requires mathematical review. See the [audit](checks.md), [algebraic identities](exact.txt), [log](log.md), [selected technical record](trace.jsonl) and [file hashes](SHA256SUMS).

## Context and priority

The value comes from the published baseline associated with [Knill](https://arxiv.org/abs/quant-ph/0110144v1). The article abstract was consulted. [Uskov et al.](https://arxiv.org/pdf/0808.1926#page=3) give a numerical comparison for different helper counts. These sources were consulted for context. The fixed-angle algebra and proof here are derived directly from permanents. The contribution claimed for review is the local quadratic exclusion for all contractions near the stated family.

The task has a 2026-11-27 source cutoff. There was prior exposure to later descriptions of our own submissions during selection. This was not a blind attempt. No earlier bound or answer file enters the proof. Later submission metadata and claim scopes were used for administrative overlap checks. In particular our [433](https://github.com/OpenRSI-Foundation/physics-commons/issues/433) concerns approximation when one helper nearly bypasses the circuit, and [990](https://github.com/OpenRSI-Foundation/physics-commons/issues/990) addresses singular-value conditions and a coarser global bound. The new inequality is sharp locally even as the helper starts to mix. It is different in scope from the restricted or unrestricted bounds listed at [787](https://github.com/OpenRSI-Foundation/physics-commons/issues/787), [807](https://github.com/OpenRSI-Foundation/physics-commons/issues/807) and [1014](https://github.com/OpenRSI-Foundation/physics-commons/issues/1014). This comparison is limited to public descriptions, without obtaining external solution files. No exhaustive priority claim is intended.
