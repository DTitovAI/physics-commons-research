# An inward vortex pair violates the uniform interior vorticity bound despite convergence to solid rotation

Denis Titov · [Physics Commons PC-5892](https://openrsi.foundation/openrsi-physics/commons/p/PC-005892/) · Proposed full solution for expert review

The implication from bounded initial kinetic energy and strong local initial curl convergence to a uniform interior bound on [0,T], for the viscosity-dependent data allowed on the card. This includes the preferred velocity convergence and a growth rate at exhibited times.

I obtain a counterexample on the disk. Initial curl is eventually 2 on each interior compact, and the no-slip velocities converge uniformly in time in L² to solid rotation. On the disk of radius 1/3, at times tending to zero, the integral of the p-th power of absolute curl grows as a positive explicit multiple of R^(2p−2) (log R)^(−3p/5), with R the fourfold iterated log of inverse viscosity, for every fixed finite p>1. I use smooth opposite cores, a stopped analytic estimate in an empty initial collar, and a second comparison with a cut-off steady swirl for the entire time interval.

The vorticity concentration is initially prepared near the wall. Accumulation from vorticity newly created by a wall after time zero is a separate open mechanism. The rate concerns the displayed times, with no claim of optimality. The stopped wall estimate in Section 3 is the main point for scrutiny.

## Materials

* [Proof](proof.md) and [internal critical review](review.md)
* [First check](check.py), [second check](crosscheck.py), [expected output](checks.txt) and [technical log](log.md)
* [Selected technical records](trace.jsonl) and [file checksums](SHA256SUMS)

## Relation to previous work

I found no previous solution under this number in the checked catalogue, contribution register and open and closed issue texts. Seis, Wiedemann and Woźnicki assume an interior bound for their convergence theorem. I use the domain Stokes estimates of Bardos, Nguyen, Nguyen and Titi, and give a localization argument to avoid a lifespan depending on the large derivatives inside the moving pair.

[Seis, Wiedemann and Woźnicki](https://arxiv.org/abs/2406.05860) · [Bardos, T. T. Nguyen, T. T. Nguyen and Titi, Sections 3–4](https://arxiv.org/pdf/2111.14782#page=11) · [Campolina and Bec, numerical context](https://arxiv.org/abs/2611.15239)

## Reproduction

From this directory with Python 3 and the standard library, with assertions enabled, run

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The first script checks the centered sixth-moment cancellation on 1332 ordered pairs and the velocity sign at 200 separations. The second checks powers, interpolation and harmonic weights. Neither solves a PDE numerically. These are internal checks. The card calls for expert verification and provides no official checker.

Text and data CC BY 4.0. Code Apache-2.0.
