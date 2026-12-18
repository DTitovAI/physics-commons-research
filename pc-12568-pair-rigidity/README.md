# PC-12568 · When pair data preclude equilibrium

**Proposed negative answer** to the [positive-temperature representability question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12568) based on [Zhang and Torquato, §VII](https://arxiv.org/abs/2004.02378).

At density one in the plane, a random translated lattice has a smooth ensemble pair density and an ordinary structure factor equal to it in cycles units. Both are strictly positive off the origin. Their very deep zero at the origin determines every interior position from the exterior for **any** stationary process with these pairs. This excludes ordinary positive-temperature continuum Gibbs kernels. A second argument gives infinite specific relative entropy to Poisson and a quantitative lower bound on spectral mass at bounded entropy cost. It also rules out conventional finite-cost Gibbs bulk limits, including with neutralizing backgrounds.

A separate ergodic example on the line has smooth positive pair density, absolutely continuous finite-window laws and a spectral gap. The planar example is nonergodic. The line example can have spectral peaks away from the gap. The argument does not decide ground-state realization, singular base measures or general limits with unbounded thermodynamic cost.

## How to check

Read [the proof](proof.md) and [the source comparison and internal review](review.md) first. The Commons card calls for expert assessment. There is no official checking program for this card. The supplied tests are independent of any project checker.

From this directory, using Python 3 with NumPy (tested with Python 3.12.14 and NumPy 2.3.5), run

```sh
python3 -B check.py
```

Compare to [checks.txt](checks.txt), allowing for last-digit differences. Run with assertions enabled. The script tests finite examples. For the auxiliary [Lean lemmas](Bounds.lean), use Lean 4.35.0 with Mathlib in a configured project, running `lake env lean Bounds.lean` from a directory containing that file. See [the Lean report](lean-report.txt). Neither the numerical study nor the auxiliary lemmas constitute a formal verification of the main result.

[Development log](log.md) · [Selected technical events, UTC](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher. Research, drafting and testing assisted by OpenAI Codex. Submitted for independent mathematical review.
