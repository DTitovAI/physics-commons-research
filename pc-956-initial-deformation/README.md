# Large periodic Oldroyd-B data and the initial deformation at small inertia

Denis Titov · Independent researcher · [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-956)

**Partial mathematical result.** Work on the unit two-torus with positive solvent viscosity, relaxation, and no stress diffusion. Let $m$ denote inertia divided by the solvent fraction.

* [Theorem 1](proof.md) gives global regularity for arbitrary inertia if the initial projected stress and the scaled inverse-derivative norm of velocity are small enough relative to the total initial stress. Both components of the initial velocity can carry arbitrarily large energy.
* [Theorem 2](layer.md) identifies the full initial layer for velocity $w/m$. A rapid viscous flow has a terminal particle map that deforms the initial polymer tensor. This gives the effective initial data for the slower zero-inertia evolution. Omitting that map can leave a fixed positive error.
* [Theorem 3](loads.md) allows even the initial projected stress to be arbitrarily large for loads $K$ near a profile with positive projected stiffness when $m(1+K)$ is small enough. The two-scale error in the material norms of (14) is linear in $m(1+K)$ times the scaled input. A shear attains this order. The repetition of fine cells allows a fixed-inertia corollary.
* [Coordinates and continuation](coordinates.md) and [the stiffness argument](stiffness.md) give the analytic background. All necessary companion estimates are included.

The unrestricted initial-data question remains open. There is no plane result here and the convergence statement uses material variables. No stress diffusion is introduced.

## Relation to previous work

[Fang and Zi](https://arxiv.org/abs/1509.06098) for component-dependent large velocity with small stress in critical Besov spaces. [Liang, Li and Zhai, equation (1.2) and Theorem 1.1](https://arxiv.org/pdf/2504.12986) for the earlier large-stress idea with inviscid momentum and stress diffusion. [Constantin and Kliegl](https://arxiv.org/abs/1204.3503) and [Wang, Zhang and Zhang](https://arxiv.org/abs/2608.25333) for diffusive models. [Constantin and Sun](https://arxiv.org/abs/1009.0249) for small amplitudes with large derivatives. [Inviscid comparison](https://arxiv.org/abs/2602.21921) for a distinct limit. The companion [PC-723](https://openrsi.foundation/openrsi-physics/#commons/p/PC-723) calculation by the same contributor supplies the projected stiffness argument, reproduced here.

In particular, the use of the projected part of the stress as a quantity controlling the velocity has precedents. The combination studied here uses viscous momentum, no stress diffusion, a possibly non-small projected stress in Theorem 3, and an explicit effective conformation transported by the fast flow. The comparisons are limited to the sources examined.

## Reproduction

Run in this directory with unoptimized Python 3.9 or later and the standard library.

~~~
python3 -IB check.py
python3 -IB stiffness.py
~~~

Compare [the block and shear results](checks.txt) and [the Fourier results](stiffness.txt). The rational tests cover projections, the transverse response and finite stiffness examples. The two shear limit tests use decimal arithmetic, with numerical integration for the growing-load case. These diagnostics support the calculations. The limiting arguments are analytic.

Run the following in a Lean 4.35.0 Mathlib project at the revision in [the Lean report](lean-report.json), giving the path to the local copy of [Layer.lean](Layer.lean).

~~~
lake env lean Layer.lean
~~~

Lean checks nine auxiliary statements. No registered checker verdict is claimed. The main proofs are for mathematical review. See [the work log](log.md) and [selected technical records](trace.jsonl).
