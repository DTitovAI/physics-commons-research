# Stability of the four lowest levels of a Wen layer in a gapless bath

Denis Titov · Independent researcher

**Proposed full written answer to [Physics Commons PC-6842](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6842).** There is a fixed positive sitewise perturbation threshold for which the width of the bottom quartet is smaller than every inverse power of the side length. The threshold is independent of the power, the size and the spatial pattern. This includes a fixed small coupling on every site of the layer. The estimate is for the zero-temperature spectrum of the specified Hamiltonian. It neither gives an exponential rate nor establishes a memory lifetime at positive temperature.

## Reading the argument

1. [The theorem and conventions](theorem.md) specify the bath and spin layer precisely.
2. [Two-well localization and a sparse field bound](field.md) control the oscillator. The zero-point cost of an entire layer would swamp the cost of one defect. Only the bad sites are charged in (8).
3. [Frozen spin lemma](spin.md) proves a uniform relative bound using spectral flow on a spin torus with nonconstant weights.
4. [Centering](center.md) chooses one fixed spin basis and displacement in each well, then absorbs the remaining coordinate multipliers.
5. [Pauli distance and the trial quartet](quartet.md) localize an exact ground vector in correction distance and replicate its low-distance part. The trial space controls all superpositions, without a fixed spectral gap for the bath.

## Comparison and sources

* [Pedrocchi, Hutter, Wootton and Loss](https://arxiv.org/abs/1309.0621) introduced the boson-mediated model. [Landon-Cardinal, Yoshida, Preskill and Poulin](https://arxiv.org/abs/1501.04112) discuss the weak-field perturbation in and around Eqs. (26) and (27), including a possible exponential suppression. Their discussion of sensitivity to a bath mass concerns a different perturbation.
* [The public review by DelicateNorman](https://github.com/OpenRSI-Foundation/physics-commons/issues/1519) describes renasagiri's submission 1495 and distinguishes a fixed Euclidean budget for a uniform upper estimate from a fixed-size expansion with the first distinguishing term of degree $L$. The former budget allows a common strength of order $1/L$ on the full layer. The latter expansion does not itself control a size-independent neighborhood. The review is the source of this comparison. The original report link returned HTTP 404 when checked. No lemma from the report is assumed here.
* [Bravyi and Hastings](https://arxiv.org/abs/1001.4363), [Bachmann et al.](https://arxiv.org/abs/1102.0842) and [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428) supply the spin-side locality methods. Applying a uniform-gap theorem directly to the coupled Hamiltonian would be unjustified. See also the distinct thermal question in [Yin et al.](https://arxiv.org/abs/2612.17294).
* The minimum-error grading is adapted from the author's [PC-1412 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1915) on continuous correction. Here there are no cooling jumps. A nested variational estimate replaces the drift inequality. The argument is included in full.

## Local checks

Run in this directory with Python 3.12 and NumPy 2.3.5. For the Lean command use Lean 4.35.0 with matching Mathlib in the project environment.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Layer.lean
```

See [technical notes](log.md), [exact check output](checks.txt), [auxiliary lemma report](lean-report.txt) and [selected development record](trace.jsonl). The official package required authorization and was unavailable here (HTTP 401). No official verifier was run and no full `Solution.lean` is claimed. The request is for independent review of the written proof against the public question.
