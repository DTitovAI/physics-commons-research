# Uniqueness of the planar round trip maximizing Thomas rotation

Denis Titov · proposed solution to [PC-91452](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91452)

**Theorem.** For every proper duration $S>0$ there is exactly one maximizing
history modulo a fixed element of $SO(2)$, for the signed angle and the
constraints in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14191).

I build on Xinglang Zhang and Zhiqing Cui,
[The largest Thomas rotation on a round trip, fixed version](https://github.com/DelicateNorman/thomas-round-trip/blob/0102c2834d2b01a6f20cbf975b01d64828e9f9d4/proof.pdf)
(ZC). In particular I use their structure theorem, §§1–4, including the
exclusion of extra turns. They give short- and long-duration uniqueness.
I prove that **the entire admissible three-turn equation, before maximizing,
has one root for every duration**. Two different global maximizers could
otherwise exchange dominance without bifurcating locally at either of them.
The key is a nonsingular action Hessian at every root, combined with
compactness of all the roots on bounded parameter intervals.

## 1. Set-up and the shooting equations

As in ZC (3), divide proper time and both spatial components of four-velocity
by $S$. Use time interval $[0,1]$, curvature parameter $\rho=S^2$ and
metric
$$
 dx^2+dy^2-\frac{\rho(x\,dx+y\,dy)^2}{1+\rho(x^2+y^2)}
 =\frac{dx^2}{G}+G\,d\eta^2,\qquad
 G=1+\rho x^2,\quad y=\sqrt G\,\frac{\sinh(\sqrt\rho\,\eta)}{\sqrt\rho}.
$$
Use the continuous convention at $\rho=0$. The functional is a positive
multiple of $\int x\,d\eta$ on these closed paths, since the primitives
have the same area derivative after scaling. We include $\rho=0$ as the
Euclidean starting point. For each $\rho\ge0$ ZC give existence, and
every maximizer, in suitable rotated axes, moves at unit metric speed with
$$
 r=h+\lambda x,\quad L=x+B,\quad Q=G r^2-L^2,\qquad
 (r\dot x)^2=Q,\qquad r G\dot\eta=L.                         \tag{1}
$$
Here $h,\lambda>0$, $|B|<h$. The component of $Q>0$ containing zero
has finite ends $-a<0<b$ which are simple roots. We require $r>0$ on
the closed interval. Starting at rest in physical space, the velocity
coordinate $x$ visits $0,-a,b,-a,0$ in order. These are exactly the
parameter restrictions used below. Put
$$
 \mathcal I(f)=4\int_{-a}^0\frac{f(x)}{\sqrt Q}\,dx+
               2\int_0^b\frac{f(x)}{\sqrt Q}\,dx .
$$
The equations are
$$
 \mathcal I(r)=1,\qquad \mathcal I(xr)=0,\qquad
 \mathcal I(L/G)=0.                                          \tag{2}
$$
Indeed these give time, mean $x$, and closure of $\eta$. Conversely (1)
reconstructs a unique path with the prescribed turns without pauses.
Reflection of time preserves $x$ and negates $\eta$, giving zero mean $y$.
We call any such parameter triple solving (2) a root. All further
arguments concern every root.

Here are useful identities. Closure gives $-a<-B<b$ and
$$
 a-B=r(-a)\sqrt{G(-a)},\qquad b+B=r(b)\sqrt{G(b)}.             \tag{3}
$$
In particular $h\le a+b$ since $r$ interpolates its endpoint values.
Adding the equations gives $a+b\ge2r(-a)+\lambda(a+b)$, so $\lambda<1$.
For $\gamma=\sqrt{1+\rho(x^2+y^2)}$,
$$
 \lambda\int_0^1\gamma\,dt=2\sqrt{h^2-B^2}.                  \tag{4}
$$
This is the boost identity of ZC. To check it also on arbitrary roots,
$(r\dot x)'=Q'_{\!x}/(2r)=\rho x r+\lambda G-L/r$ by (1),
and $\dot y=\rho xy\dot x/G+\gamma\dot\eta$.
Direct differentiation gives
$$
 \frac{d}{dt}\left(\frac{r\dot x\,\gamma-\rho x y L}{G}\right)
   =\lambda\gamma-\dot y .
$$
Integrate using the two opposite endpoint signs of $\dot x$.

## 2. A moment matrix for the derivative

On the open parameter domain at fixed $\rho$ define
$$
 J=4\int_{-a}^0\frac{\sqrt Q}{G}\,dx+
   2\int_0^b\frac{\sqrt Q}{G}\,dx .
$$
Then $\nabla_{h,\lambda,B}J=(\mathcal I(r),\mathcal I(xr),-\mathcal I(L/G))$.
At a root this vector is $(1,0,0)$. For an increment $(u,v,w)$ put
$P(x)=L(u+vx)-rw$. The second derivative in this direction is
$$
 -2\,\operatorname{Fp}\int_{-a}^{b}
    \frac{(1+\mathbf1_{x<0})P(x)^2}{Q(x)^{3/2}}\,dx .          \tag{5}
$$
Here Fp means the constant term after cutting off small endpoint distances
and discarding inverse square root divergences. The sign and normalization
follow by twice differentiating $\sqrt{Gr^2-L^2}/G$.

For detail on moving endpoints, simple roots depend smoothly on the
parameters. At each end one can use distance to the moving root, then
its square root, to see smoothness of the integral. The first derivative
has integrable inverse square root singularities and no boundary term.
Cut the first derivative integral at distance $\epsilon$ from each root.
The omitted terms are $O(\sqrt\epsilon)$ together with their derivatives
in the moving coordinates. Differentiating the truncated integral produces
boundary terms of the form $c\epsilon^{-1/2}+O(\sqrt\epsilon)$, with
zero constant term. This proves (5). Smooth changes of endpoint coordinate
with nonzero derivative preserve this finite part since replacing a cutoff
by $c_1\epsilon+O(\epsilon^2)$ adds no constant to its inverse square root.
The point $x=0$ is fixed during the differentiations.

The increment-to-polynomial map is onto the quadratics of degree at most
two. Indeed $r(-B)=h-\lambda B>0$ by (3) and positivity of $r$, so
evaluation at $-B$ first determines $w$ and division by $L$ gives $u,v$.
It suffices to prove that the form inside (5) has two negative and one
positive direction in its inertia.

## 3. A projective normalization and the position of the cut

There is an increasing fractional linear change
$$
 x(t)=C\frac{t-z}{1+ut},\quad -1\le t\le1,\quad C>0,\quad
 |z|<1,\quad 0\le u<1,\qquad
 Q(x(t))=D\frac{(1-t^2)(1-k t^2)}{(1+ut)^4}                  \tag{6}
$$
with $D>0$, $0\le k<1$. Here $t$ is an integration variable, no longer
proper time, and $u$ is a new parameter. For $\rho=0$ take an affine
change, $k=u=0$. Otherwise the other two roots are real, one on each
side by the signs just beyond the simple inner roots and at infinity.
Write them as $-d,c$ with $d>a,c>b$. The sum of roots gives
$d-a-(c-b)=2(h/\lambda-a+b)>0$.
After affinely mapping the inner roots to $-1,1$, the outer ones are
$-D_1,D_2$ with $D_1>D_2>1$. Substitute $(t+u)/(1+ut)$ in that
affine coordinate. Choose $0<u<1/D_2$ so that
$$
 (D_1+u)/(1+D_1u)=(D_2-u)/(1-D_2u).
$$
The two sides start in reverse order to their order at the right limit.
Their common value is greater than one and equals $1/\sqrt k$.
Factoring the quartic proves (6).

Define $d\nu=dt/\sqrt{(1-t^2)(1-kt^2)}$. Since $r$ is positive,
$r(x(t))=r(x(0))(1+vt)/(1+ut)$ for $|v|<1$. From $\mathcal I(xr)=0$
and (6), $z$ is the mean of $t$ for the measure
$$
 (1+\mathbf1_{t<z})\frac{1+vt}{(1+ut)^2}\,d\nu .
$$
The ratio of this weight to $1+t$ is nonincreasing, including the
downward jump. Hence, by the covariance inequality for oppositely ordered
functions and evenness of $\nu$,
$$
 z\le \frac{\int t^2\,d\nu}{\int d\nu}
 \le \frac{1}{1+\sqrt{1-k}} .                               \tag{7}
$$
For the last inequality increase the weight by another factor
$(1-kt^2)^{-1/2}$, increasing the mean of $t^2$ by the same covariance
argument. The new integral of one is $\pi/\sqrt{1-k}$ by the sine
substitution followed by the tangent substitution. The integral of
$t^2$ is the difference from $\pi$ divided by $k$, with the continuous
interpretation at zero. The covariance comparisons follow by integrating
the product of the two differences over two independent copies.

Under (6) a quadratic transforms to $p(t)=(1+ut)^2P(x(t))$, again freely
ranging over the quadratics. The denominator powers in (5) cancel.
Dividing by positive constants including $(1-k)^{-3/2}$, we are left with
$$
 \mathcal F(p)=\operatorname{Fp}\int_{-1}^1
  \frac{p(t)^2 W(t)}{1-t^2}\,d\mu(t),\quad
 W(t)=\left(\frac{1-k}{1-kt^2}\right)^{3/2},\quad
 d\mu(t)=\frac{1+\mathbf1_{t<z}}{\sqrt{1-t^2}}\,dt .           \tag{8}
$$
## 4. Inertia without numerical parameters

The vector $1-t^2$ is strictly positive for (8) in the sense
$\mathcal F(1-t^2)>0$. We find a negative plane.
Let $\mathcal F_0$ denote (8) with $W=1$ and the same cut.
Since $W(\pm1)=1$ and $W\le1$, the subtraction
$\mathcal F_0-\mathcal F$ is an ordinary nonnegative integral.

Use $p=\ell-c(1-t^2)$ with $\ell=\alpha+\beta t$ the chord of $p$.
Write $M=\int d\mu=3\pi/2+\arcsin z$, $E$ for expectation under $\mu/M$,
$m=Et=-\sqrt{1-z^2}/M$ and $s=E(1-t^2)>0$. On the plane $Ep=0$,
$c=E\ell/s$. Direct expansion gives
$$
 \mathcal F_0(p)=D_-\ell(-1)^2+D_+\ell(1)^2
     -M\left[\beta^2+(E\ell)^2/s\right],                   \tag{9}
$$
where
$$
 D_-=-\tfrac12\sqrt{(1-z)/(1+z)},\qquad
 D_+= \tfrac12\sqrt{(1+z)/(1-z)} .
$$
Indeed the chord of $\ell^2$ exceeds $\ell^2$ by $\beta^2(1-t^2)$.
The two endpoint coefficients are the finite parts for the affine
basis $(1\mp t)/2$ in (8) with $W=1$. Their full-interval contributions
are zero, and the additional left interval gives the displayed values
by the primitives $-\sqrt{(1-t)/(1+t)}/2$ and
$\sqrt{(1+t)/(1-t)}/2$ respectively.

For $z\le2/3$, the positive term is controlled by
$$
 \ell(1)^2\le \left[(1-m)^2+s\right]
                   \left[\beta^2+(E\ell)^2/s\right].
$$
The first bracket is at most $25/9$ since $M\ge\pi>3$.
If $z\le0$, $D_+\le1/2$. If $0<z\le2/3$, $D_+\le\sqrt5/2$
and $M\ge3\pi/2$. Thus $D_+[(1-m)^2+s]<M$ in both cases.
This proves strict negativity on the plane away from zero.

For $z>2/3$, write $w=\sqrt{1-k}$. By (7), $0<w<1/2$.
Here apply the chord calculation to the weighted measure. Specifically,
put $M_W=\int W\,d\mu$ and replace $E$ in the choice of plane and the
square bracket of (9) by expectation for $W\,d\mu/M_W$, with the
corresponding $s_W$. The identical expansion holds with $M_W$ and
endpoint coefficients $D_{\pm,W}$. We have $D_{-,W}\le D_-<0$ and
$$
 D_{+,W}=D_+-\int\frac{1-W(t)}{2(1-t)}\,d\mu
 \le D_+-\frac{\pi k}{2w}<0 .                                \tag{10}
$$
Indeed $1-W\ge k(1-t^2)/(1-kt^2)$, and using just one copy of the
arcsine measure gives the stated subtraction by symmetry. Finally
$2D_+\le\sqrt{1+2/w}$ by (7), whereas $\pi(1-w^2)>\sqrt{w^2+2w}$
for $0<w<1/2$. This proves (10) and again gives a strictly negative plane.

Consequently (8) has inertia $(1+,2-)$ in all cases. By (5) the Hessian
of $J$ has inertia $(2+,1-)$, in particular is invertible. By the implicit
function theorem every root of (2) locally continues uniquely with $\rho$.

## 5. No roots can enter through the boundary

Take any sequence of roots with $\rho$ in a compact interval $[0,R]$.
Unit speed gives $|\dot x|\le\sqrt{1+Rx^2}$, so $a,b$ are uniformly
bounded. The same speed bound for $\eta$ gives $|\eta|\le1$, so $\gamma$
is uniformly bounded as well. Equations (3) bound $h,\lambda,B$.
Pass to convergent subsequences of parameters and endpoints.

* If $h\to0$, (4) implies $\lambda\le2h$ and (3) gives $a+b\to0$.
  On the whole interval $Q''\to-2$ uniformly. Thus
  $Q\ge(x+a)(b-x)/2$ there eventually, by concavity of the difference.
  The integral $\mathcal I(r)$ tends to zero by the bounded arcsine
  integral and $\sup r\to0$, contrary to (2).
* If $\lambda\to0$ with limiting $h>0$, (4) forces $|B|\to h$ in
  the limit. The limiting $Q$ has a simple root at zero since its
  derivative there is $-2B\ne0$. The nonnegative limiting interval
  for $Q$ must have zero as an endpoint. The two ends cannot both be
  zero by (3). But the paths $x$ have a uniformly bounded Lipschitz
  constant, go through both extrema, and have zero mean. A uniform
  subsequential limit lying on one side of zero must vanish throughout,
  which contradicts that nonzero endpoint.
* With both limiting $h,\lambda$ positive, (4) gives
  $h^2-B^2\ge\lambda^2/4>0$ at the limit. The roots bounding the interval
  therefore stay on opposite sides of zero. If $r(-a)=0$ at the limit,
  (3) gives $B=a$ and $h=\lambda a$, contradicting $\lambda\le1$ and
  $|B|<h$. Hence the limiting $r$ is uniformly positive there.
  A multiple zero at either endpoint or an interior zero of the limiting
  nonnegative $Q$ would make the time integral diverge, since a zero of
  order at least two gives a nonintegrable inverse square root.
  This contradicts Fatou's lemma applied to the nonnegative time
  integrands extended by zero outside the moving intervals, whose
  integrals equal one.

Thus the limit is interior to the admissible domain for the multipliers.
The integrals pass to the limit by the simple-root substitution in §2,
so (2) persists. This is the required compactness. Each fiber is now
compact and discrete, hence finite. Its size is locally constant, including
one-sidedly at zero. Indeed continue each of the finitely many roots and
apply compactness to any supposed extra sequence converging in parameter
to this fiber.

## 6. Counting at the Euclidean endpoint

For completeness here is the starting count, using ZC §5. At $\rho=0$
write $D_x=\int_0^1 x\,dt$, $\mathcal A=\int x\,dy$ and $\zeta=B/h$.
From $(r\dot x)'=\lambda-\dot y$ and $r\dot y=x+B$,
$$
 \int_0^1 r\dot x^2\,dt=\mathcal A-\lambda D_x,\qquad
 \int_0^1 r\dot y^2\,dt=\mathcal A .
$$
The sum is $h+\lambda D_x$, so the first integral is $h/2$.
Integrating $(r^2\dot x)'=\lambda r\dot x^2+\lambda r-L$ and
using (4) gives $(1-\lambda^2)D_x=h\lambda/2-B$.
Thus $\zeta=\lambda/2$.

Write $(\dot x,\dot y)=(\sin\theta,-\cos\theta)$.
Then $r=(h-\lambda B)/(1+\lambda\cos\theta)$ and
$dt/d\theta=(h-\lambda B)/(1+\lambda\cos\theta)^2$, by differentiating
$r\dot y=L$ and continuing across turns. On the second half the angle
runs from $\pi$ to $5\pi/2+\arcsin(\lambda/2)$. The endpoints of this
half have $y=0$ by symmetry. Hence
$$
 0=\int_\pi^{5\pi/2+\arcsin(\lambda/2)}
       \frac{\cos\theta}{(1+\lambda\cos\theta)^2}\,d\theta .
$$
On $0<\lambda<1$ the integral decreases strictly since the derivative of
the integrand is nonpositive and strictly negative off its zeros, and
the moving upper end contributes negatively. There is at most one
$\lambda$. Then (4) gives $h=\lambda/(2\sqrt{1-\zeta^2})$.
Existence follows from ZC's maximizer at zero curvature.
Therefore the count is one at zero and by §§4–5 remains one for every
finite $\rho\ge0$. The reconstruction in §1 and scaling back give the
claimed uniqueness for every $S>0$.

The included numerical checks are diagnostics of the formulas and moving
endpoint terms. No numerical threshold, choice of quadrature or observed
continuation is needed for the proof.
