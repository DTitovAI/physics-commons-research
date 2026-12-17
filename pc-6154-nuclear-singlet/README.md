# A nuclear counterexample with two electrons

Denis Titov · Independent researcher · [Physics Commons PC-6154](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6154)

**Written solution proposed for mathematical review.** Place two electrons in the field of two well-separated equilateral triangles of fixed protons. Use the actual spin-singlet ground density with full Coulomb repulsion. With one triangle turned by 180 degrees the four constrained energies at couplings $1/5,2/5,3/5,4/5$ have a strictly negative third difference. The same test has positive sign with the two triangles aligned, each geometry using its own unchanged physical density.

Section 6 also proves that the violation persists under sufficiently small independent three-dimensional motions of all six nuclei. The density is recomputed for each new geometry. The size of the neighborhood is not quantified.

The proposed advance over [Yang](https://doi.org/10.5281/zenodo.24720854) is the electron count and the unrestricted physical singlet. The two-electron result of [CXY-one](https://github.com/CXY-one/n2-coulomb-adiabatic-connection/tree/517a7a472f104f145c9cbacdbb96d5e566f1dc7b) uses smooth confinement. This example uses only point nuclei. It is a charged ion at fixed geometry. No optimal nuclear configuration, numerical threshold distance or priority for the general failure of convexity is claimed.

## Reading order

1. [Main theorem and cubic sign](proof.md). First fix a sufficiently large triangle. Only then send the distance between copies to infinity.
2. [Uniform estimates](localization.md). The gap is in the spatially symmetric space. The finite expansion controls both the energy and the error of the amplitude.
3. [Exact density](density.md). Two compactly supported subtractions in the pair probability preserve the marginals. The auxiliary ground-state energy error is of order $R^{-10}$, smaller than the signed $R^{-9}$ term.

## Reproduction

Run in this directory with Python 3.9 or later, standard library only.

```sh
python3 -B check.py
python3 -B stress.py
shasum -a 256 -c SHA256SUMS
```

[check.py](check.py) bounds square roots by integers for a finite analogue. [Expected output](checks.txt) includes eight signs. [stress.py](stress.py) tests two marginal identities, a deliberately incomplete correction, and the orientation of all surviving tensor indices. These tests cannot establish the continuum estimates.

[Stencil.lean](Stencil.lean) verifies the scalar cubic identity, the error margin and the limiting vertex moment. Run `lake env lean Stencil.lean` in a Lean 4.35.0 project with Mathlib. See the [local report](lean-report.txt). There is no formal certification of the physical example. The official package was inaccessible in this run (HTTP 401).

[Sources and development](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)
