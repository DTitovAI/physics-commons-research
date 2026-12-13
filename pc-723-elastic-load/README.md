# Stability, instability and the final deformation for PC-723

Denis Titov · Independent researcher · [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-723)

**Partial mathematical result.** Consider the nondiffusive periodic creeping-flow equation with its stated coefficients. The pressure-balanced component of the initial conformation can be arbitrarily large. Whether the response to a small relative perturbation remains uniformly bounded as the load grows depends exactly on a quadratic form on incompressible displacement gradients.

* [Theorem 1](proof.md) proves global smoothness and positivity near profiles with a positive stiffness gap. The constants tolerate arbitrary integer dilations with a common gap, and high frequencies in the perturbation. Static pressure balance for the full initial tensor predicts the terminal displacement gradient with a sharp inverse-square load error.
* [Theorems 2 and 3](instability.md) give the converse for uniform time-one response and construct a smooth positive, radially loaded equilibrium with exponential amplification. The solution remains smooth through the observation time.
* [Equations, norms and continuation](coordinates.md) supplies the common analytic framework.

The criterion characterizes stability under increasing load. It does not characterize all globally smooth solutions. Neither blow-up nor global regularity for unrestricted data is proved. The separate inertial calculation uses the background estimate developed here.

## Relation to previous work

[AIM 080](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/080-non-diffusive-oldroyd-b.md) and [OP-00621](https://clopen.solutions/OP-00621/) for the nondiffusive problem. [Kupferman, Mangoubi and Titi](https://arxiv.org/abs/0709.1455) for the three-dimensional continuation criterion. [Constantin and Sun](https://arxiv.org/abs/1009.0249) for stability with small amplitudes and potentially large derivatives. [Wang, Zhang and Zhang](https://arxiv.org/abs/2608.25333) for the stress-diffusive comparison. [Jovanović and Kumar](https://viterbi-web.usc.edu/~mihailo/papers/jovkumPOF10.pdf) for earlier transient growth in inertialess channel shear flows.

The initial-data condition uses the stiffness of a nonconstant, pressure-balanced tensor and a small relative perturbation in a Fourier algebra. The unstable example starts from a quiescent, freely relaxing base state. Its growth parameter is the load at fixed material constants. This distinguishes it from perturbing driven channel shears by increasing the Weissenberg number. The comparisons are limited to the sources examined.

## Reproduction

Use unoptimized Python 3.9 or later with its standard library. Run from this directory.

~~~
python3 -IB check.py
python3 -IB annulus.py
python3 -IB stiffness.py
~~~

Compare [polynomial and shear checks](checks.txt), [radial test](annulus.txt) and [Fourier test](stiffness.txt). The first two include exact algebra. The decimal shear examples are numerical diagnostics. The Fourier program independently recovers a constrained energy Hessian by a centered second difference for finitely many modes at five dilations. It does not certify the infinite-dimensional gap.

Run the following in a Lean 4.35.0 Mathlib project at the revision in [the Lean report](lean-report.json), giving the path to the local copy of [Elastic.lean](Elastic.lean).

~~~
lake env lean Elastic.lean
~~~

Lean checks seven auxiliary algebraic statements. The PDE results are written proofs for mathematical review. There is no official checker verdict. See the [work log](log.md) and [selected technical records](trace.jsonl).
