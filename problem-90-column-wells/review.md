# Scope and internal checks

For which genuinely three-dimensional wells can the loss in the operator-valued first-moment lift be recovered from the distribution of one-dimensional negative spectra?

My [#1042](https://github.com/OpenRSI-Foundation/physics-commons/issues/1042) concerns Coulomb fields with azimuthal barriers. This separate sufficient condition uses finite-depth cores, empty collars and chord distributions, with arbitrary measurable center shifts. The earlier issue is listed for scope comparison only.

Scientific source cutoff 2026-11-26. The earlier Commons title was seen for administrative comparison. No post-cutoff scientific input, author code, record data or existing answer files were used in the proof.

[Read and Schulz, (2.1)](https://arxiv.org/html/2609.10478v2) · [Laptev and Weidl, Theorems 2.1 and 2.2](https://arxiv.org/pdf/math-ph/9903007)

No priority claim is made. The comparisons use public administrative descriptions and issue metadata. They do not constitute a review of later proofs. The checks below are internal.

## Main risks

1. Freezing the last coordinate does not commute with horizontal derivatives. The proof uses a form inequality and a two-dimensional operator-valued estimate, tested on finite tensor sums. No eigenbasis depending on position is used to diagonalize the kinetic term.
2. Replacing a multiwell column by independent full-line wells could give the wrong sign. Neumann cuts with empty collars lower the operator. At finite collar length the boundary logarithmic derivative is $p\tanh(3p)$ in magnitude. Omitting the factor overestimates the boundary penalty.
3. The third branch enters at scaled half-width $\pi$. It is included in the averaged test. For each nonempty cell every upper proposal is checked with exact fractions. Placing a proposed upper point slightly below the root fails the sign check. The averaged bound at 4 is uniform over all smaller half-lengths. The reverse test at 9/2 checks the failure of the sufficient condition with rational lower brackets.
4. An independent numerical test reverses integration order. Set $s_j(p)=(j\pi/2+\arctan(w/h))/h$. Then
$$
\overline R_b(A)=\frac{3}{A^3}\sum_j\int_0^1 p^3(A^2-s_j(p)^2)_+\,dp .
$$
This follows by writing $p_j(a)^4$ as the integral of $4p^3$ up to its endpoint. Quadrature in $p$ gives 0.1463046 at 15/4 with collars, 0.1462807 at 4 on the line and 0.1489204 at 9/2 on the line. These are diagnostics only. The proof uses rational certificates.
5. For the unit-depth radius-four ball the actual moment is at least the Ritz lower endpoint and at most $4\cdot 4^3/(45\pi)$ by the theorem. The finite trial space cannot certify the upper estimate. In the other direction, the large-ball obstruction concerns the upper estimate and cannot certify a lower bound on the true trace.

## Background

The [one-dimensional half-moment bound](https://arxiv.org/abs/math-ph/9806012) motivates a weaker thin-well test. In a constant square well the inequality $\sum\kappa_j\le\int W/2$ would control $\sum\kappa_j^4$ by $a^4 M^2$. Requiring $a^3/2\le c_*$ would then suffice, or total scaled width below about 1.33. Keeping the individual branches and their chord distribution gives the wider ranges here.
