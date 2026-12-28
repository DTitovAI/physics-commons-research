# PC-629 · Phase dispersion on a prepared lattice of bound pairs

Denis Titov · Independent researcher · assisted by OpenAI Codex

Partial result on selected observables in a specially prepared sector. Approach to equilibrium of the general gas and the dominant ergodic component question remain open. The modulus of the density mode in §3 stays above 0.96 for all times. The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000629/) allows a mechanism for specified observables and preparations in an explicit attractive system. [Simon's 1984 Problem 2B](https://math.caltech.edu/SimonPapers/R27.pdf#page=4) is the historical motivation. The dominant-component scenario is open here.

Two-dimensional particles with one stable pair potential form a prepared array of bound pairs at density $1/800$. Four real contacts between neighboring sites keep the interaction graph connected. Opposite halves initially have different kinetic energies. Internal orbits fall out of phase, while an actual wave remains in the centers. For every energy per particle in $[-.501,-.499]$, the spatial kinetic contrast, the anisotropy, and a force balance all relax to the values of the **unrestricted microcanonical ensemble**. The horizontal share of kinetic energy starts above 98 percent and tends to one half. There is a simultaneous large-size and late-time bound for typical prepared samples. The graph is connected but the relative motions separate exactly, so this is local conversion of kinetic and potential energies with dephasing. It does not prove heat transport, ergodicity, or a thermal distribution of all speeds.

* [Proof and comparison](proof.md), including time intervals, assumptions and a nonrelaxing observable.
* [Internal audit](review.md) and [work log](log.md).
* [Exact checks](check.py), [direct force audit and illustration](crosscheck.py) and [recorded output](checks.txt).

Run from this directory with Python 3 and the standard library, with assertions enabled.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The second program includes a reproducible 131072-particle illustration at energy per particle $-.5$. Its residual center perturbation and block-sum shifts are set to zero. It samples the remaining variables with seed 629 after the direct force experiment. Its readings may oscillate strongly before relaxing. The finite run illustrates the proof and does not certify a limit.

The package also includes a selection of timestamped technical evidence in `trace.jsonl` and checksums in `SHA256SUMS`. The numerical checks are internal. The catalogue lists expert verification.
