# A coherent signal with exact speed $2n/(2+n)$

Denis Titov · Independent researcher · [Physics Commons PC-3085](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3085)

**Proposed written solution of the public existence question.** A single mobile particle on the empty spine has maximal speed 2. At any fixed filling $0<n<1$, the late-time speed of every interior fractional contour of the specified commutator is $2n/(2+n)$. The squared signal saturates at $8n(1-n)$. The transition layer is Gaussian on the $\sqrt t$ scale. An exact product also gives monotonicity with distance at every fixed time.

The Hamiltonian is deterministic and has finite range on a decorated half-plane. Occupations of physical spins route a two-channel quantum walk through occasional long detours. The construction needs unbounded transverse space, has additional local conserved quantities, and uses two control flips as probes. The stricter checker milestone of a single translation-invariant spin-half chain and local $X,Z$ probes remains outside this claim. The result is specific to this model and its probes.

- [The Hamiltonian and contour proof](proof.md)
- [Exact spin trace, infinite volume and monotone product](echo.md)
- [Source and development record](log.md) · [Selected technical events](trace.jsonl)

## Local checks

Use Python 3.9 or later for [check.py](check.py). The exploratory [stress.py](stress.py) was run with Python 3.12 and NumPy 2.3.5.

```sh
python3 -B check.py
python3 -B stress.py
shasum -a 256 -c SHA256SUMS
```

[Exact finite output](checks.txt) covers 4,094 routing configurations, 256 hopping signs, the four rotation signs and sample moments. The floating-point tests compare 144 finite path echoes with the proposed product. Forty-eight also use a sum over all occupied subsets. A separate test checks 756 nested compressions. These checks probe the derivation and cannot establish a thermodynamic or large-time limit.

In a Lean 4.35.0 project with Mathlib run `lake env lean Front.lean`. [Front.lean](Front.lean) checks the scalar speed bounds, a trace inequality under its hypotheses and the scalar determinant modulus identity. [Local report](lean-report.txt) · [Checksums](SHA256SUMS). The official package probe returned HTTP 401. No official run or full formal proof is claimed.
