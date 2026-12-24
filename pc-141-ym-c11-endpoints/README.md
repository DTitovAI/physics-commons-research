# YM-C11 · A rational lower bound for the SU(3) Wilson plaquette

A partial contribution to [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), [block YM-C11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C11/). For the normalized real plaquette trace at $b=2$ in a periodic four-dimensional hypercube of any integer side at least three, the expectation exceeds $91/200$. Its expectation in each periodic subsequential limit is at least $91/200$.

## Materials

[Proof](proof.md) · [Internal checks](audit.md) · [Recorded output](check_output.txt) · [Technical note](log.md) · [Three selected replays](trace.jsonl) · [Checksums](SHA256SUMS).

Use Python 3.9 or later with the standard library. Keep the three programs in the same directory. No network or numerical libraries are needed.

```
python3 -I -B certificate.py
python3 -I -B audit.py
python3 -I -B controls.py
```

The first program verifies the rational matrix and character inequalities. The second checks the corner contractions in coordinates. The third exercises the incidence counts, a removed constraint and the Taylor degree. See the [audit](audit.md) for interpretation of the deliberately unsuccessful controls.

## Comparison

- My [#4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [#4325](https://github.com/OpenRSI-Foundation/physics-commons/issues/4325) give lower endpoints 0.431 and 0.4468 for sides from five. See the [original proof](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md) and [electric-sector refinement](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md).
- Jinchen He, [#4871](https://github.com/OpenRSI-Foundation/physics-commons/issues/4871), [#5255](https://github.com/OpenRSI-Foundation/physics-commons/issues/5255) and [#5256](https://github.com/OpenRSI-Foundation/physics-commons/issues/5256), develops the cut, multi-link estimates and short-period comparison. The provenance section in the [proof](proof.md) links the exact lower-bound files. The [short-period lower bound](https://github.com/Greyyy-HJC/PC-141-C11/blob/30da5661eb364f128daa705ea047ca97d9987532/short-periods/lower.md) is 0.4541 for sides from three. The gain here is 0.0009 on that same range.
- The [upper proof in #5256](https://github.com/Greyyy-HJC/PC-141-C11/blob/30da5661eb364f128daa705ea047ca97d9987532/short-periods/torus.md) reports 0.6765 for sides from five. If paired with that endpoint, the width for the limiting problem goes from 0.2224 to 0.2215. That upper result is credited to Jinchen He and is not an input to the new proof. The requested width of 0.001 is still out of reach of this comparison.
