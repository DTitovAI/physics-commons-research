# Internal attempt to falsify the construction

This is an internal mathematical audit. There has been no external
verification of this proof in these materials.

## Quantifiers and the model

The input is a universal assertion with an arbitrarily reducible
slope threshold. Fix $d=3$ and $A=I$ first. The slope parameter can
then be arbitrarily small, at fixed ellipticity. The domain is chosen
after the solution. The problem allows this order for a counterexample.
The lifted bottom lies locally in the harmonicity region wherever
its height is positive. On the rest of the plane the trace of the
uniformly convergent data is zero. Only the indicated patch has a
zero boundary condition. Imposing it on the whole bounded boundary
would force triviality. The two signs in Section 8 also rule out a
construction producing only boundary critical points.

## An alternative check of the length gain

A corrugation can shorten a curved arc. Check Section 5 using just
three points. In the tangent and normal frame at the cell midpoint
take the two consecutive chords of its displaced endpoints and
midpoint, ordered along the arc. Write $k=K a_{j-1}/R$. On a
half-cell the turning angle has modulus at most $kh$. Before
displacement each chord has tangent component at least
$h/2-Ck^2 h^3$ (integrate $\cos\theta\ge1-\theta^2/2$) and normal
component of modulus at most $Ckh^2$. The midpoint displacement
is normal. At each endpoint the displacement costs at most
$C a r k h$ in the tangent direction. Thus each new forward
component is at least $h/2-C(k^2h^3+a r k h)$. By (3) the absolute
normal component is at least $m a r/4-Ckh^2$. It is at least
$m a r/8$ on further decreasing the fixed scale ratio, since
$kh^2\le8K\lambda H^2 a r$.

For a chord of components $(p,q)$ with $p>0$ and length $\le h$
by (5), its length exceeds $p$ by at least $q^2/(2h)$. Adding both
and dividing by $h$ gives a positive gain at least
$m^2 a^2/(256H^2)$ before losses, while relative losses are at most
$C(K^2\lambda^2 H^2+K\lambda)a^2$. All choices can still be made with
a single fixed $\lambda$ before choosing $a_0$. This check also
identifies why the factor $a_{j-1}$ in the curvature bound matters
when amplitudes decrease. The case $a=0$ produces no gain.

## A second bound on the total perturbation

Fix the old base point $x$ of (8). A later layer of size $s$ has
pointwise data at most
$C a\,2^\ell w(x)s^2(1+|Y-x|/r)^{1/2}$
by disjointness in that layer and (7). In the two regions of (8)
the kernel derivatives on its support are bounded by
$C(r+|Y-x|)^{-3-k}$. Integrating over the whole plane as an upper
bound gives the factor
$$
  2\pi r^{-1-k}\int_0^\infty t(1+t)^{-5/2-k}\,dt
   =\frac{2\pi r^{-1-k}}{(k+1/2)(k+3/2)} .
$$
This recovers the geometric factor $(2\lambda^2)^\ell$ without
counting future centers. With a spatial weight growing linearly,
the corresponding integral for $k=0$ diverges. Thus the power
$1/2$ cannot be replaced by 1 in this check. Spatial weight control
uses local Taylor comparison at the old scale and scale separation
for the far comparison, rather than a positive uniform lower bound
on the normal derivative.

## Other failure modes

* If a root of $G_j$ over the old curve were used as a boundary lift,
  its derivative could vanish. Lifts are made only over offset disks
  where $u_z\ge 2r w_i$. The root near the old curve is computed for
  the divided function on the plane. These are separate operations.
* Growth of total length alone gives no dimension estimate. The
  constant-speed change on each cell, the local arc condition and
  the uniform tail displacement enter (11). Even multiple limiting
  preimages of one point would be accounted for by that argument.
* The initial trace is not itself the target contact set. The sign
  segment uses the final function at positive height, and its length
  and distance to the chosen point both go to zero. Changing the
  kernel sign would also change the lift direction.

## Numerical diagnostics and their limits

[check.py](check.py) checks rational inequalities, including a
possible endpoint tail estimate. In a shell
$Tr\le|x_i-x|<2Tr$ with $T\ge H/4$, packing by balls of radius
$Hr/4$ gives count $\le (12T/H)^2$. A weight ratio $\le8\sqrt T$
and inverse cube $\le 8/(Tr)^3$ suffice. Sum with ratio bounded
by $3/4$. This only tests the endpoint choice of $H$.
[crosscheck.py](crosscheck.py) independently evaluates a finite
Poisson integral for 24 disks, with the smooth radial profile
$\exp(-16t^2/(1-16t^2))$ for $t<1/4$ and zero elsewhere.
It directly brackets two normal shifts by bisection. Its moderate
spacing and data are illustrative. There is no inference about
infinite iteration from the quadrature. [Recorded output](checks.txt).

## Literature and overlap

[Gallegos](https://arxiv.org/pdf/2201.12307#page=5) distinguishes the
interior contact question from singular points. The results for
[$C^1$-Dini domains](https://arxiv.org/abs/2102.07281) and for
[Hölder continuous normals](https://arxiv.org/abs/2402.08881) impose
additional regularity. The [non-Dini construction](https://arxiv.org/abs/2212.01541)
addresses singular points, for which vanishing of the gradient is
part of the definition. No singular-set example is used as evidence
of interior contacts here. A literature search has limits and does
not certify novelty.

Sections 1–9 are intentionally shared by the two submissions.
Each has its own statement and Section 10 and can be checked by
itself. The Lipschitz counterexample suffices to disprove the two
universal claims. Only the second example gives the stated
continuously differentiable endpoint.

## Specific endpoint for PC-6789

Infinite length could coexist with countable rectifiability. For
our example a stronger test is available. Uniformly in the ball
center, (11) implies a bound of order
$t/(\log(1/t))^{c_*a_0^2/2}$ as $t\downarrow0$
by summing $\log(1+c_*a_j^2)\ge c_*a_j^2/2$.
Thus even a countable union of finite-length pieces has zero mass.
The upper box estimate for the compact subset allows arbitrary
small positive excess powers, consistent with dimension one.
If instead $a_j=a_0/(j+1)$, the product in the upper length estimate
stays bounded and (13) would no longer follow. This control separates
the role of continuous slope from accumulated length expansion.
This answers the exact question in the negative.
