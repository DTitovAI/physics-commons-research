# 1. Surface-order comparison for one pinned cell

All constants denoted by C or c are numerical and may change. Use unit quaternions. The deficit of a square is $d_p=1-\operatorname{sc}U_p=\tfrac12|1-U_p|^2$. In a cell $[0,d]^3$ with d edges per side pin precisely the links on the six faces, and set
$$
 E_c=\sum w_p d_p,\qquad w_p=1/2 \text{ on the surface},\quad w_p=1\text{ elsewhere}.
$$
Let m be its minimum and $Z_c(\gamma)$ the integral of $\exp(-\gamma E_c)$ over the remaining links with probability Haar measure.

**Claim.** For $d\ge d_0$, $\beta\ge A d^7$, $\beta\ge e^2$, there is one number $G=G_{\beta,d}>0$ independent of the boundary with
$$
 G e^{-C d^2-C\beta m}\ \le\ Z_c(\beta),\qquad
 Z_c(\gamma)\ \le\ G e^{C d^2-c\beta m}\quad
 (\beta(1-1/d)\le\gamma\le\beta).
 \tag{1}
$$
A second conclusion, valid without temperature or small-field restrictions, concerns any minimizer $U^0$ and any competitor U. There is a vertex gauge g equal to the identity on the entire boundary with
$$
 \sum_{e\parallel z} |U_e^g-U^0_e|^2\le C d^3 E_c(U),\qquad
 \sum_{e\perp z}|U_e^g-U^0_e|^2\le C d^2 E_c(U).
 \tag{2}
$$

The distinguished direction z may be chosen in advance. The saving in the second estimate will be used on all transverse planes of a chunk at once.

## Straightening the reference and eliminating a forest

Take an energy minimizer by compactness. First use a common gauge for both fields, allowed to change the boundary coordinates together. Write z for the vertical direction. On a layer of minimum horizontal energy (at most $2m/(d+1)$), set every reference x-link and the y-links of column zero to 1. On that layer each other y-link differs from 1 by at most the sum of plaquette chords along its row. Squaring and summing gives squared norm at most $Cdm$ on the layer. Set every reference z-link to 1 by extending this frame vertically. Each horizontal reference link changes by a plaquette chord per layer, hence
$$
 \sup |U^0-1|\le C\sqrt{d m},\quad
 \sup_z\|U^0_h(z)-1\|_2\le C\sqrt{d m},\qquad
 \|U^0-1\|_2\le C d\sqrt m .
 \tag{3}
$$
Here h means horizontal and all sums use counting measure. Pinned links need not initially be close to 1.

For the competitor fix the vertical links to 1 except the last link at the top of each interior column. Start at the bottom and leave both ends fixed. All side verticals are already pinned to 1. This is an exact forest elimination. Given the eliminated Haar variables their products specify the interior vertex gauges. The remaining variables are independently translated on the left and right, so integration over the eliminated variables contributes 1. The number M of remaining free links is $2d(d-1)^2+(d-1)^2$, obtained from the $d-1$ interior horizontal layers and the last verticals.

Put $E=E_c(U)$. Differences from the reference of the horizontal links, denoted by a, start at zero on the bottom layer. Up to layer $d-1$ take differences of the vertical strips and use the sums of chords of the two fields. The top horizontal links coincide. Thus
$$
 \|a\|_\infty+\sup_z\|a(z)\|_2\le C\sqrt{dE},\qquad
 \|a\|_2\le Cd\sqrt E.
$$
Write V for the last vertical links. For a top square on a horizontal bond $i\to j$ write its chord vector as
$H_{ij} V_j - V_i H'_{ij}$,
with H just below and $H'$ on the top. The norm is the plaquette chord. Subtract the reference vector $H^0-H'$ and use the reverse triangle inequality for the norms of $H^0(V_j-1)$ and $(V_i-1)H'$. The discrete gradient of the **scalar** $|V-1|$ has squared norm at most $C(dE+E+m)$. This scalar vanishes on the rim. Summation along x from the rim gives
$$
 \|V-1\|_\infty\le C d\sqrt E,\qquad \|V-1\|_2\le C d^{3/2}\sqrt E .
$$
This proves (2) on undoing the common reference gauge.

## Linear estimates and the small chart

Use pure imaginary Lie coordinates $U_e=\exp(Y_e)U_e^0$ on the M remaining links, with Y zero on the pins and forest. Write $Y=(a,v)$, now using a for the horizontal **coordinate** and v for the last vertical coordinate. Let F be the array of face path differences, multiplied by $\sqrt{w_p}$. Use the two length-two paths from the same corner, horizontal first in each vertical face, with the top convention above. Thus $2E=\|F(Y)\|_2^2$. Let D be the corresponding oriented curl at the identity and put $H=\|DY\|_2$. The previous strip argument applied to linear differences gives
$$
 \|a\|_\infty+\sup_z\|a(z)\|_2\le C\sqrt d\,H,\quad
 \|a\|_2\le CdH,\quad
 \|\nabla v\|_2\le C\sqrt d\,H,\quad
 \|v\|_\infty\le CdH,\quad
 \|v\|_2\le Cd^{3/2}H .
 \tag{4}
$$
In fact the last-layer curl is $a(d-1)+\nabla v$, and v vanishes on the rim. In particular D is injective, its smallest singular value is at least $cd^{-3/2}$ and its norm is bounded by bounded incidence.

Fix $\tau=A_0d^3/\beta$ for a sufficiently large absolute $A_0$, then choose A sufficiently large. We have $\tau\le c_0 d^{-4}$ with $c_0$ as small as needed. For $E\le\tau$ all coordinates use the unique chart near zero and the same bounds as (4) hold for a and v with $\sqrt E$ in place of H, except that the gradient estimate for v is not needed in that version. This follows from the chord estimates and the local logarithm.

Let $L=F'(0)$. Then
$$
 \|(L-D)Y\|_2\le C d^{3/2}\sqrt m\,H.                         \tag{5}
$$
For horizontal coordinates each coefficient error is bounded by C times the sum of reference distances on its face. Use their total norm in (3) and $\|a\|_\infty$ in (4). For v only the top two horizontal layers enter, giving $C\sqrt{dm}\|v\|_\infty$. This layer distinction saves a factor $\sqrt d$.

## Control of the odd term

For $m\le\tau$ and $dH$ sufficiently small write $F=F_0+LY+B(Y,Y)+J$, with B the quadratic Taylor coefficient. Then
$$
 \|B(Y,Y)\|_2\le C d^{3/2}H^2,\qquad
 \|J\|_2\le C d^{5/2}H^3.                                      \tag{6}
$$
Here are details that also validate the chart on the upper sublevel. Faces away from the top vertical strip involve only horizontal variables. Their terms of degree at least two cost $C\|a\|_\infty\|a\|_2$, and degree at least three costs an extra $C\|a\|_\infty$. At the top the expression is
$$
 e^{a_{ij}}H^0_{ij} e^{v_j}-e^{v_i}H'_{ij}.
$$
Terms of order at least two involving a cost $C(\|a\|_\infty+\|v\|_\infty)\|a(d-1)\|_2$. Pure vertical terms of order at least two have the form
$H^0_{ij}R(v_j)-R(v_i)H'_{ij}$ with $R(v)=\exp(v)-1-v$.
Replace both horizontal coefficients first by 1. The cost for the difference of the two remainders is at most $C\|v\|_\infty\|\nabla v\|_2$. Restoring the coefficients costs at most $C\sqrt{dm}\|v\|_\infty^2$ by (3). These bounds apply also to just degree two. Starting instead at degree three gives one extra factor $C(\|a\|_\infty+\|v\|_\infty)$. All estimates follow by the power series and the difference of powers formula, with no commutation needed. Inserting (4) and $m\le c_0d^{-4}$ proves (6).

For $E\le\tau$, use the actual coordinate sup bounds from the chart in one factor of each quadratic estimate, using (4) in the other. This bounds $\|F-F_0-LY\|_2$ by $C d^{3/2}\sqrt E H$ without any preliminary assumption on H. Along with (5) and $\|F-F_0\|\le 2\sqrt{2E}$ it implies $H\le C_1\sqrt E$. Conversely $H\le C_1\sqrt\tau$ ensures the chart by (4), increasing $C_1$ to at least 1 if needed.

Stationarity at the minimizer gives $\langle F_0,LY\rangle=0$. On the ball $H\le C_1\sqrt\tau$, (5) and (6) yield
$$
 E=m+\tfrac12 H^2+P(Y)+\mathcal E,\qquad
 P(Y)=\langle LY,B(Y,Y)\rangle,\quad
 |\mathcal E|\le C\big(d^{3/2}\sqrt m+d^3\tau\big)H^2.             \tag{7}
$$
In particular the cross term of $F_0$ with J costs at most $C d^{5/2}\sqrt m H^3$, absorbed since $dH$ is small. The Haar density of the M links is
$c_*^M\prod_e(\sin |Y_e|/|Y_e|)^2$ with $c_*=(2\pi^2)^{-1}$.
Its logarithmic correction is between $-Cd^3H^2$ and 0 by (4).

## Integration

Take $G=c_*^M\int_{\mathbb R^{3M}}\exp(-\beta H^2/2)\,dY$. We have
$$
 (c\beta^{-3/2})^M\le G\le(C\beta^{-3/2})^M,\qquad
 Z_c(\gamma/2)\le (C\beta^{-3/2})^M .
$$
For the lower bound on G use the bounded norm of D. For the other two bounds select M distinct, full-weight squares. For each free horizontal link take the strip square directly below it, ordered from bottom to top. Both vertical links of each such square are 1. For each last vertical link in an interior column take the top xz square immediately to its left (in the negative x direction), ordered along x from the left rim after all horizontal links. The selected plaquette products form a triangular change of variables with respect to this ordering. Each uses one new link multiplied or inverted with earlier links and fixed data. Thus this map preserves product Haar. The corresponding minor of D has diagonal blocks $\pm\mathrm{Id}$, so the Gaussian estimate follows by dropping all other squares and changing variables in the same order. The Haar estimate follows by dropping the other deficits and using $\int e^{-c\beta(1-\operatorname{sc}U)}dU\le C\beta^{-3/2}$ from the three-dimensional exponential chart and the positive deficit off it. For $m\le\tau$, replacing the quadratic coefficient 1 in the exponent by $1\pm\eta$, with
$$
 \eta=C(1/d+d^{3/2}\sqrt m+d^3\tau+d^3/\beta)<1/2,
$$
covers (7), the Haar correction and the allowed variation of $\gamma/\beta$, keeping the cubic term with its actual coefficient. The cost in either direction is at most
$$
 C d^3\eta\le C d^2+C d^{9/2}\sqrt m
 \le C' d^2+\beta m/8
$$
in the logarithm, since $d^9/\beta\le C d^2$.

For the upper integral extend P from $H\le C_1\sqrt\tau$ to all Y by radial projection in the H norm. The extension is odd and $C d^{3/2}\tau$-Lipschitz in H by polarization of the cubic bound from (6) and the nonexpansiveness of ball projection. For a standard Gaussian X and an L-Lipschitz function f,
$$
 \mathbb E e^{f(X)-\mathbb E f(X)}\le e^{\pi^2 L^2/8}.
$$
Indeed introduce an independent copy, use Jensen for its expectation, express the difference by integrating the derivative along the quarter-circle rotation of the pair and apply Jensen again in the angle. The rotated point and velocity are independent standard Gaussians, so the scalar derivative conditional on the point has variance at most $L^2$. Smooth approximation proves the Lipschitz case. In orthonormal coordinates for H the variance is $1/(\beta(1-\eta))$. The cost of $\exp(-\gamma P)$ after extension is therefore at most
$$
 \exp(C\beta d^3\tau^2)\le \exp(C' d^2).
$$
For the lower integral restrict to $H^2\le\tau$. This captures at least half the narrower Gaussian since $\mathbb E H^2=3M/(\beta(1+\eta))$. Symmetry pairs opposite cubic exponents, whose mean is at least 1. These estimates prove the small-chart comparisons.

The omitted upper part $E>\tau$ costs at most $\exp[-\gamma(m+\tau)/4]Z_c(\gamma/2)$, including when $m>\tau$. The choice of $A_0$ makes the factor from $\tau$ absorb $\exp(CM)$ in the comparison to G. For the lower bound when $m>\tau$ keep just the M remaining links after forest elimination within $\beta^{-1/2}$ of their minimizing values. Bounded incidence gives energy at most $2m+Cd^3/\beta$, and volume at least $(c\beta^{-3/2})^M$. The cost relative to G is absorbed in $\exp(-C\beta m)$. This proves (1) for arbitrary pinned data.
