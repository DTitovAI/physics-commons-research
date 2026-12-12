# Four macroscopic distances recover the dissipation, with a near-minimax design

PC‑4615 · Companion to [the single-radius theorem](proof.md)

Use the normalization and assumptions of the main paper through equation (3). The following recovers the mean dissipation exactly at finite viscosity, without knowing which low shell supplies which amount of power. It uses spherical averages at four fixed radii, not just four individual velocity pairs. No limit interchange or inertial-interval assumption is needed.

## 1. Recovery and its third-order-only version

Take any $0<r_1<r_2<r_3<r_4\le\pi$. Solve
$$
 \sum_{i=1}^4 w_i\Phi(\sqrt{n}\,r_i)=1,\qquad n=1,2,3,4,        \tag{8}
$$
where $\Phi(x)=15j_2(x)/x^2$. The solution is unique by §2. With $Y= -5 B/(4r)+15\nu(T-3S)/(2r^2)$ from (3),
$$
 \boxed{\qquad \varepsilon=\sum_i w_i Y(r_i).\qquad}          \tag{9}
$$
Indeed the forcing has precisely four *possible* shell radii and the equations reproduce their total injection for all signed splits. The shell coefficients need not be constant over time. For the following design the stated radii are exact decimals, with dimensionless box side $2\pi$:
$$
 (r_1,r_2,r_3,r_4)=(1,\ 1.62522147,\ 2.56004138,\ 3).
$$
The weights to six places are $(2.351831,-1.865606,0.855100,-0.343305)$. Use (8) or the [higher precision values](certificate.txt) for computation, since merely rounding the weights introduces an injection-dependent error.

Use only the signed longitudinal third moments to form
$$
 C^{(3)}=-\frac{5L}{4U^3}\sum_i w_i B(r_i)/r_i .
$$
For this design
$$
 -16.5\,L^2/Re \ \le C_\varepsilon-C^{(3)}
                    \le 33.3\,L^2/Re .                         \tag{10}
$$
To see this write $\Psi_n=\sum_iw_i\Phi(\sqrt n\,r_i)$. By (3) the difference is $(\nu L/U^3)\sum |k|^2 V_k\Psi_{|k|^2}$. The [rational certificate](certificate.py) gives $-5.5<n\Psi_n<11.1$ for every positive integer $n$. Apply $\sum V_k=3U^2$. If the four low energies are known, their small direct viscous contribution can instead be kept exactly and the remaining error bounded with only the remaining total energy.

Since $L\le3\pi/4$, the four signed averages have the **same limiting value after combination** as $C_\varepsilon$ whenever either has a limit. They recover the leading constant of any rate with $Re\,C_\varepsilon\to\infty$, including logarithmic decay. In fact $Re\,C_\varepsilon\to\infty$ if and only if $Re\,C^{(3)}\to\infty$. For a single finite Reynolds number, (10) must be retained. For laminar-order rates the second moments in (9) can be essential. Nothing here evaluates the four large-scale moments from the forcing alone.

## 2. Why a universal rule on these data needs four distances

Denote $f_n(r)=\Phi(\sqrt n\,r)$. Any nonzero linear combination of $f_1,\ldots,f_4$ has at most three distinct zeros in $[0,\pi]$. Here is a zero-count argument including the origin. These even analytic functions are independent by the first four coefficients of their series and the Vandermonde determinant in $n$. They satisfy $\mathcal L f_n=-n f_n$ for $\mathcal L=\partial_r^2+(6/r)\partial_r$. As shown in the main paper, $f_1,f_2,f_3$ are positive on $[0,\pi]$ and $f_4$ crosses zero once. All four are strictly decreasing for $0<r\le\pi$ because $(j_2(x)/x^2)'=-j_3(x)/x^2$.

The ratio $f_4/f_3$ is strictly decreasing. In fact
$$
 W=r^6(f_3 f_4'-f_4 f_3'),\qquad W'=-r^6 f_3 f_4 .
$$
Thus $W$ initially decreases from zero, then increases, with $W(\pi)<0$ since $f_4(\pi)<0$, $f_3(\pi)>0$ and both derivatives are negative there. No nonzero combination of the last two functions has two zeros.

If $g$ has $q\ge2$ distinct zeros, division by $f_n$ for $n=1,2$ and Rolle's theorem show that
$$
 (r^6 f_n^2(g/f_n)')'=r^6 f_n(\mathcal L+n)g
$$
has at least $q-1$ zeros in $(0,\pi)$. Indeed the function inside the derivative has $q-1$ interior zeros and also vanishes at zero. Starting with four zeros, first eliminate $f_1$, then $f_2$. A nontrivial combination remains after each elimination, since a nonzero multiple of the eliminated positive function could not have the required zeros. The result would have two zeros in the span of $f_3,f_4$, a contradiction.

The four evaluation rows at distinct points are consequently independent, including when one point is zero. Evaluation at zero cannot be inferred universally from three distinct positive points of this interval, even by nonlinear or adaptive rules on the abstract four-dimensional response space. For an adaptive rule follow its observations on a strictly positive baseline and take a perturbation vanishing at those radii with a nonzero value at zero. A small perturbation can keep all four baseline coefficients positive. This minimality is for the four-parameter response $Y$ alone when the shell inputs are freely varied. It is not a claim that all such responses are realized by invariant Navier–Stokes measures or that four radii are necessary with other information.

## 3. Worst-case absolute error of a measurement design

Suppose $Y$ is accessible anywhere on $[1,3]$ with unknown additive error bounded pointwise by $\sigma$. Consider the minimax absolute error for recovering $Y(0)$ over unrestricted real shell coefficients. For $\sigma=1$ the value lies strictly between
$$
 5.415841178\quad\text{and}\quad5.415841181 .                    \tag{11}
$$
The upper bound uses only the four displayed distances. The lower bound is valid even if the entire corrupted response on the interval is available. Scale by $\sigma$ for general errors. This noise model is on the corrected observations $Y$, after combining moments, and does not model correlations between experimental samples.

For the upper bound use $\sum |w_i|$. For the lower, set $P(r)=\sum_{n=1}^4 d_n f_n(r)$ for the rational coefficients in [the transcript](certificate.txt). They give
$$
 \sup_{1\le r\le3}|P(r)|\le1+10^{-10},\qquad
 P(0)/(1+10^{-10})>5.415841178 .
$$
The two responses $\pm P/(1+10^{-10})$ are indistinguishable after admissible corruption to zero. Translating the pair by a common baseline also works for positive unrestricted coefficients. The upper and lower bounds therefore apply without assuming random noise or a linear recovery procedure. Observational bias in a single direction, as opposed to the angular mean, is outside (11).

**Details of the certificate.** In $t=x^2$ the expansion coefficients for $\Phi$ are $a_0=1$, $a_{j+1}=-a_j/[2(j+1)(2j+7)]$. At $x^2\le36$ use degree 24 with the first omitted term bounding the error, since the remaining terms decrease in modulus. For the matrix $A_0$ of polynomial evaluations and entry error $\delta$, set $\rho=4\delta\|A_0^{-1}\|_1$. The true weights differ in 1-norm from the polynomial weights by at most $\rho\|A_0^{-1}\mathbf1\|_1/(1-\rho)$. The script also includes rounding error for the printed weights. For the dual polynomial in $r^2$, expand on $[1,9]$ in Bernstein form and repeatedly bisect. The convex hull of the coefficients bounds the polynomial on each subinterval. Include the power-series remainder times $\sum|d_n|$. This verifies the continuum inequality, with no inference from a discrete grid.

For (10) the script uses degree 106 in $x^2$ on $1\le n<196$, with $x^2\le1764$ and decreasing omitted terms. For $n\ge196$ use
$$
 |n\Phi(r\sqrt n)|\le\frac{15}{r^3\sqrt n}(1+3/x+3/x^2),\qquad x=r\sqrt n,
$$
with $r\ge1$ and the same certified weights. The verifier also gives $-0.112<\Psi_n<0.999$ for every $n\ge5$. See [the transfer note](transfer.md) for the resulting sign test.

## 4. Finite-window implementation

For a single smooth trajectory on $[a,b]$ use time averages instead of stationary expectations. Write $V_k(t)=|u_k(t)|^2$. Equation (3) for $Y$ then has the extra term $-\sum_k\Phi(|k|h)[V_k(b)-V_k(a)]/[2(b-a)]$ because modal energy storage is retained. Hence the exact window-averaged dissipation is
$$
 \overline\varepsilon=\sum_i w_i\overline Y(r_i)
   -\frac{M(b)-M(a)}{2(b-a)},\qquad
 M(t)=\sum_k(1-\Psi_{|k|^2})V_k(t).                            \tag{12}
$$
This endpoint correction can be computed using only total kinetic energy and the longitudinal second-order function on radial intervals at the two endpoint times:
$$
 M(t)=(1-\sum_i w_i)\sum_k V_k(t)
        +\tfrac{15}{2}\sum_i w_i\int_0^1 v^4 S_{u(t)}(v r_i)\,dv .
$$
Use $\Phi(x)=15\int_0^1 v^4 j_1(xv)/(xv)\,dv$ and (2). The endpoint observations in (12) are additional data. They disappear in stationary expectation, and omitting them for a short record can bias an apparent dissipation rate. The endpoint and moment controls relate this calculation to [PC‑714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714).
