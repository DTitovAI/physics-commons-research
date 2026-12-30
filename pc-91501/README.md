# PC-91501 · A two-sided energy certificate for four electrons coupled to eight phonons

Denis Titov · proposed full solution

With four spinless fermions, antiperiodic hopping, $t=\omega=1$, $g=3/2$ and no density subtraction or zero-point energy, I obtain
$$
 -11.388571\le E_0\le-11.388397,\qquad
 0.696790\le E_{\rm sep}-E_0\le0.696965 .
$$
The gap interval has width 0.000175t. The upper bound on the physical energy is variational. For the lower bound a positive functional of the exact ground state tests finite polynomials on a compact cube of coherent amplitudes. A conditional estimate on the overlap controls both integer rounding and discarded terms at every step.

The coherent flow stays in the cube under each electronic block, and hopping preserves positive mixtures. Only the test polynomials have finite degree. The integer recurrence runs on seven representatives of the occupation masks.

[Proposal #14670](https://github.com/OpenRSI-Foundation/physics-commons/issues/14670) by Mr Jordan reports a gap interval of [0.696554910225, 0.858393518733]t. I use the scalar minimization in the [separable calculation](https://github.com/jjoshua2/open-problems/blob/8ebcb0602e03800b897e6392e9332a9a67b32c76/research/certified-Holstein-P6-AP8-exact-separable-scalar-minimum/RESULT.md) and enclose it again. The new part is a two-sided physical ground-energy certificate controlling the full oscillator tail. The [earlier bulk question](https://github.com/OpenRSI-Foundation/physics-commons/issues/13797) concerns a different target.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9+ and clang++ or g++ with C++17 and signed 128-bit integers. The main check builds [iterate.cpp](iterate.cpp) and compares exact rational bounds. Allow several hundred MB of memory. A second command, `python3 -B reference.py`, runs a smaller all-mask calculation with independently generated fermion signs and no symmetry reduction. See [reference.py](reference.py) and [its output](reference.txt). Each command creates a temporary build directory. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
