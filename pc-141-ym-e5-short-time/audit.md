# Internal checks and scope limits

These are author-side controls. The analytic proofs are in [the linked notes](proof.md). No independent verification or official checker verdict is claimed.

## Spectral edge and precision

- A spatial integral would select zero spatial momentum. The proof uses a local observation at zero spatial displacement, where each positive mass shell fills an energy ray. The shift by two time units in the notation of [Rubtsov](https://github.com/rgbeast/ym-spin-two/blob/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md) is included in our total separations.
- Part 1 allows an arbitrarily small weight near the lower edge. The lower comparison starts strictly above the edge and approaches it after taking the array limit. The estimate for each array only uses its sum of times and the bounds on the time interval. At zero edge the flat kernel equals twice that sum exactly. [check.py](check.py) compares the Cauchy inverse to an orthogonal expansion with rational data in ten cases including clustered nodes. It tests the projection residual used in Part 3 separately.
- The two bounds on the exponent in Part 3 use different grids. The bound on all probes uses total times and the construction uses shifted half-times. Rescaling all times by a common factor and all energies by its inverse leaves $bD$ and $a/b$ unchanged. The zero-edge result follows by sending the auxiliary $d>0$ to zero. In the flat example with total times in $[1,2]$ and $D=1$, the limiting coefficient is approximately 2.17845. The finite estimates use upper bounds on variation and numerical quadrature. They check the trend, while the asymptotics follow from the analytic proof.
- The worst-case cost treats all pointwise perturbations up to a fixed absolute tolerance as admissible. A correlated error model or a direct field inequality obeys different constraints. The optimal construction in Part 3 uses the edge for the existence proof. The test in Part 2 requires only the proposed threshold.

## Signs, delayed detection and conditioning

[check.py](check.py) independently expands the polynomial square and its double-angle expression for orders 1 through 33. On the flat law with $t=h=d=D=1$, the naive order-12 binary floating-point sum on the recorded run gave approximately $-4.176$ while exact rational cancellation gave approximately $0.494625$. The negative value contradicts positivity and indicates loss of precision. Raw floating-point examples are platform dependent.

For a free massless scalar the shear is $F(t)=1/(4\pi^4t^8)$. Use its second difference, as in [the physical application](proof.md), with $t=h=\ell=d=1$. Test $Q_{n,\ell}(d)/F_\ell(t)\le1$ on $[1,5]$. A first attempt expected immediate detection of the zero edge. In fact the test passes orders 1 through 38. Its first failure is at 39. It fails at every checked order from 39 through 128. The two enclosing intervals are
$$
 [0.960150069066,0.960150069067],\quad [1.078169764041,1.078169764042] .
$$
These indices depend on the example. [massless.py](massless.py) checks every order through 128 with integer enclosures. It bounds the omitted terms after order 200 of the series for $e^{1/n}$ by $2/201!<10^{-250}$, rounds products outwards and uses the correct endpoint for each coefficient sign. Before rounding for display every final interval has width below $10^{-40}$.

[models.py](models.py) evaluates selected orders at 300 and 375 decimal digits. It computes the massive shear through the series for $K_0$ and the recurrence for $K_2$, with one quadrature check. Both precisions agree after rounding in the recorded run. For mass $1/2$ the shear creates pairs starting at energy one, so the proposed inequality holds analytically at all orders. These massive numerical values carry no certified rounding bounds.

## Exact versus illustrative ambiguity

For the free-field obstruction [the proof](3-control.md) uses the first nonconstant term in the large-mass ratio of the two readings and then the inverse function theorem. The numerical illustration at two separations has 401 scalar fields on each side. The four correlations match to relative discrepancy below $10^{-11}$ in the check. The printed rounded masses are illustrative. Exact existence follows from the argument for an arbitrary finite list, independently of the numerical example. A new finite list can require a new pair of models.

## Physical inputs still needed

A preliminary description put the two regulator limits in reverse order. [The physical application](proof.md) uses mesh removal at fixed physical period followed by volume refinement as in [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). The analytic theorems begin with a fixed limiting law and use no interchange of regulator limits. Identifying that law on the required phase and bounding its low-energy weight are still open tasks. No numerical control in this package uses a measured Yang–Mills correlator.
