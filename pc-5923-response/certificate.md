# A separate enclosure of the short-pulse response

This calculation uses [the impulse formula (19)](proof.md), independently of the positive-definite kernel inequality. It applies to $\nu=0$, after taking the weak-drive limit and then the short-duration limit. It verifies a concrete example and does not prove sharpness by numerical extrapolation.

## Finite-dimensional calculation

For the impulse in the $b$ coordinate the transverse Maxwellian factor stays fixed. Use the orthonormal basis $h_n=M\,{\rm He}_n(u/\sigma)/(\sigma\sqrt{n!})$ in the parallel sector of the density norm in (14). These are the probabilists' Hermite polynomials. The initial density coordinate is $h_1$. The three-term identity for multiplication by $u/\sigma$ has coefficients $\sqrt n,\sqrt{n+1}$. Retain $0,\ldots,N$ and the field. With density coefficients $(-i)^{n-1}\sqrt{n!}\,d_n$ and real field $z$, the undamped system is

$$
 \dot d_n=k\sigma(d_{n-1}-(n+1)d_{n+1})+\mathbf1_{n=1}\omega z,
 \qquad \dot z=-\omega d_1.
$$

Omit out-of-range terms. The matrix $B$ is skew for weights $n!$ on the density and one on $z$. With $e_1$ the initial unit coordinate, form the matrix

$$
 G=2r\int_0^\infty e^{-2rt}e^{tB}e_1 e_1^\top e^{tB^\top}\,dt .
$$

Integration by parts gives $2rG-BG-GB^\top=2r e_1e_1^\top$. The damped flow decays, so there is a unique solution, and its field diagonal is the truncated response. For the parameters below every entry in these equations is rational. [hermite.py](hermite.py) solves the symmetric linear system in fractions, checks all residuals, verifies weighted skew symmetry and checks the weighted trace equals one. At zero wave number the auxiliary oscillator gives the exact control $50/101$.

## Error from all omitted modes

Put $a=|k|\sigma$. Expand both the exact and truncated propagators about the bounded field oscillator in powers of streaming by the iterated variation-of-constants formula. On levels through $m\ge1$ the free oscillator preserves support and norm. One streaming factor raises the largest possible level by at most one and costs at most $2a\sqrt{m+1}$ by the two shift norms. Starting at level one, all terms through $N-1$ streaming factors coincide. For the remainder put the full respective propagator at the left of $N$ factors, bounding it by one. The factors to the right are finite Hermite sums in the streaming domain, so this finite expansion requires no boundedness of the full streaming generator. Each remainder is bounded by $(2at)^N\sqrt{(N+1)!}/N!$ using the simplex volume. Thus the field error in time norm with measure $2r e^{-2rt}\,dt$ is bounded by

$$
 d_N=2(a/r)^N\frac{\sqrt{(N+1)!(2N)!}}{N!}.
$$

Both field norms are at most one. Their squared norms therefore differ by at most $2d_N$. The script uses an upward integer square-root bound on $d_N$ and rounds the reported endpoints outwards.

## Reproduction

Run the two programs listed in the [guide](README.md) with assertions on. See [checks.txt](checks.txt). Take $r=1/10$, $\omega=\sigma=1$, $k=m/1000$, $m=1,2,3$ equally likely. The three enclosures at orders 6, 8 and 10 nest for each mode. At order 10 the mean is enclosed in $[0.4950426405,0.4950426450]$. The displayed endpoints in the proof use the infinite-mode error. No assertion here concerns the nonlinear fraction at a specified nonzero amplitude.
## Independent time-domain diagnostic

An optional second computation uses no Hermite cutoff. At $\nu=0$, integrate the linear kinetic equation along free streaming after the impulse with the common factor $e^{-rt}$ stripped off. The velocity integral of $b_v e^{-ikut}$ is $-ikt\exp[-(k\sigma t)^2/2]$. Gauss's law gives

$$
 H(t)=-\omega G(t)-\omega^2\int_0^t G(t-s)H(s)\,ds,\qquad
 G(t)=t\exp[-(k\sigma t)^2/2].
$$

For $\omega=\sigma=1$, [volterra.js](volterra.js) computes this convolution by trapezoids up to time 120. Both endpoint products vanish. It applies trapezoids to (19) and combines the results for time steps $0.08,0.04,0.02$ with weights $(1,-20,64)/45$ to cancel second and fourth order errors. The exact tail above 120 is bounded by $e^{-24}$ by contractivity. The discretization error is not certified. The [extrapolated value](volterra.txt) is inside the rational enclosure. Only the Hermite calculation supplies rigorous numerical endpoints.
