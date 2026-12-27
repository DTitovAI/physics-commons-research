# A continuously differentiable boundary with a nodal trace of non-sigma-finite length

**PC-6789. Proposed full negative answer.** For every $\varepsilon>0$
there is a bounded $C^1$ domain in $\mathbb R^3$ with a patch of slope
less than $\varepsilon$ and a nonzero harmonic function continuous
on its closure, zero on this patch. The interior nodal contact set
contains a compact subset of Hausdorff and upper box dimension exactly
one whose $\mathcal H^1$ measure is not sigma-finite. On the patch
the gradient of the boundary graph has modulus
$O(1/\sqrt{\log(e/t)})$ at distance $t\downarrow0$. This rules out
countable rectifiability even modulo a null set. We use $A=I$.

The related PC-6787 construction with a fixed amplitude already
obstructs rectifiability for Lipschitz graphs by excess dimension.
The separate point here is failure on $C^1$ graphs at the critical
dimension. We prove it with decaying amplitudes and an accumulated
length estimate. We make no claim of excess dimension in the $C^1$ case.

## 1. What has to be constructed

Write $X\in\mathbb R^2$ and $z>0$. The contact set means
$\Sigma\cap\overline{\{u=0\}\cap\Omega}$, the set denoted by $S'_\Sigma(u)$
in [Gallegos, p. 5, Further questions](https://arxiv.org/pdf/2201.12307#page=5).
There are two distinct issues here. The singular set estimates of
[Kenig and Zhao](https://arxiv.org/abs/2102.07281) use a Dini hypothesis.
The [non-Dini examples of Kenig and Zhao](https://arxiv.org/abs/2212.01541)
concern vanishing gradients. A zero gradient by itself does not imply
approach by interior nodal points. We will exhibit opposite signs on
segments wholly inside the domain at arbitrarily small scales.

The construction works backwards. We prescribe negative Dirichlet data
on separated disks on the plane. Their harmonic extensions move a
regular zero curve of the normal derivative in the complement of the
disks. Inside each disk we then lift the plane to a zero of the **final**
harmonic function. Thus the boundary perturbations have disjoint
supports even though their effects on the zero curve accumulate.

Here is the common construction used for PC-6787 and PC-6789. All estimates
needed below are included. Fix a smooth function $0\le\psi\le1$ supported
in $B(0,1/2)\subset\mathbb R^2$ with positive integral. Use amplitudes

$$
 0<a_0\ll1,\qquad a_{j-1}/2\le a_j\le a_{j-1}\quad(j\ge1),
 \qquad r_j=r_0\lambda^j .
$$

We choose a fixed small $\lambda>0$, independent of $a_0$, and
$r_0>0$ sufficiently small depending on $a_0$. Constants in the estimates
are uniform in the generation. We detail the order of choices below.

Start with
$$
 u_0=zG_0,\qquad G_0(X,z)=(|X|^2-1)/2-z^2/3,\qquad
 \Gamma_0=\{|X|=1\}.
$$
The horizontal and vertical Laplacians of $u_0$ cancel. At each step
we subtract the upper half-space Poisson extension of a smooth,
nonnegative function $f_j$,
$$
 P_z(Y)=\frac{z}{2\pi(|Y|^2+z^2)^{3/2}},\qquad
 u_j=u_{j-1}-P_z*f_j,\qquad G_j=u_j/z.
$$
Off the closed data disks, $G_j$ extends smoothly and evenly across
$z=0$ by this formula. Write $g_j=G_j(\cdot,0)$ there. We track a
simple smooth closed curve $\Gamma_j$ of regular zeros of $g_j$.
We need no description of other zeros.

## 2. Inductive estimates and the data disks

At step $j\ge1$ put $R=r_{j-1},\ r=r_j,\ a=a_j,\ \Gamma=\Gamma_{j-1}$,
$G=G_{j-1},\ g=g_{j-1}$ and, on $\Gamma$, put
$w(x)=|\nabla g(x)|>0,\ \nu(x)=\nabla g(x)/w(x)$.
Use a fixed $\rho=1/100$ and a constant $K\ge10$ with $K a_0<1/100$.
The inductive estimates are as follows.

* The old closed disks have distance at least $2R$ from $\Gamma$.
  For $x\in\Gamma$, on $|X-x|\le\rho R,\ 0\le z\le\rho R$,
  $$|D^2G(X,z)|\le K a_{j-1}w(x)/R.$$ 
  In particular the curvature modulus on $\Gamma$ is at most
  $K a_{j-1}/R$, by twice differentiating $g=0$ along arclength.
* Points at chord distance at most $\rho R$ on $\Gamma$ can be
  joined along it with length at most twice their chord distance.
* For every $x,y\in\Gamma$,
  $$ w(y)/w(x)\le4(1+|x-y|/R)^{1/2}. $$
  The total length is at least $2\pi$.

Use Euclidean operator norms. The circle and $G_0$ satisfy these
estimates for $r_0<\min(10^{-3},a_0)$, with $w=1$.

Fix a sufficiently large $H\ge100$. Divide $\Gamma$ into
$N=\lfloor{\rm length}(\Gamma)/(Hr)\rfloor$ equal arcs of length
$h\in[Hr,2Hr]$, with arclength midpoints $x_i$.
Take $\lambda$ so small that $100Hr<\rho R$. Put
$$
 c_i=x_i+4r\nu(x_i),\qquad D_i=\overline B(c_i,r/2),
 \qquad f_j(X)=\sum_i a r^2 w(x_i)\psi((X-c_i)/r).
$$

Distinct $x_i$ are at least $Hr/2$ apart in the plane. Otherwise
the short joining arc would have length less than $Hr$. Likewise
each endpoint of the partition has distance at least $Hr/4$ from
every $x_i$. The centers $c_i$ are separated by at least $Hr/3$.
Each $D_i$ has distance at least $3r$ from $\Gamma$. Indeed, if
$|y-x_i|\le10r$ with $y\in\Gamma$, Taylor's inequality for $g(y)=g(x_i)=0$
gives
$$ |\nu(x_i)\cdot(y-x_i)|\le 50 K a_{j-1} r^2/R< r/2 .$$
Outside that ball use the triangle inequality. The new disks are
also disjoint from the old ones. All estimates refer to the disks,
including the collars where the data vanish.

## 3. Local estimates for the harmonic perturbation

For $z>0$ let $F=G-G_j=(P_z*f_j)/z$. For each $x\in\Gamma$,
on $|X-x|\le 2r,\ 0\le z\le2r$,
$$
  |D^k F(X,z)|\le C a r^{1-k} w(x),\qquad k=0,1,2.                 \tag{1}
$$
At $x=x_i$ and $z=0$,
$$
 F(x_i,0)\ge m a r w(x_i),\qquad
 m=\frac{\int\psi}{2\pi(9/2)^3}>0.                              \tag{2}
$$
At each partition endpoint $x$, $F(x,0)\le C H^{-1/2} a r w(x)$.

Here and below, a constant $C$ may increase between occurrences.
In (1) and the endpoint bound it is independent of $H,K,\lambda$
under the preceding restrictions. To see this, the kernel of $F$
has derivatives of order $k$ bounded by $C_k(|X-Y|+z)^{-3-k}$.
For $Y\in D_i$ in (1) the denominator distance is bounded below by
a fixed multiple of $r+|x_i-x|$, using the $3r$ clearance for nearby
indices. The mass of the bump is $a r^4 w(x_i)\int\psi$. In a dyadic
range $T\le 1+|x_i-x|/r<2T$ there are at most $C T^2$ points by
planar packing and $w(x_i)/w(x)\le C T^{1/2}$. Thus the normalized
sum is bounded by $C\sum_T T^{-1/2-k}$ over dyadic $T\ge1$.
For an endpoint start at $T\ge H/8$. The single central term proves
(2), since all the terms are nonnegative. The same estimates (1)
with base $x_i$ apply over $D_i$ for $0\le z\le r$ after omitting
its own bump, by separation from the other centers.

## 4. Moving the curve without losing separation

For each $x\in\Gamma$, solve
$$
  g_j(x+s(x)\nu(x))=0 .
$$
On the normal interval $|s|\le r$ the derivative in $s$ lies between
$w(x)/2$ and $2w(x)$ by the Hessian hypothesis and (1), for small
$a_0$. At zero the value is $-F(x,0)$. Thus the solution is unique
in that interval, smooth along the curve, and
$$
 0\le s(x)\le C a r,\qquad
 s(x_i)\ge (m/2) a r,\qquad s(\text{endpoint})\le(m/4) a r.        \tag{3}
$$
For the last inequality fix $H$ large enough using the endpoint
bound. Set $Q(x)=x+s(x)\nu(x)$. At $Q(x)$ we have
$$
 |\nabla g_j(Q(x))-w(x)\nu(x)|\le C a w(x),                        \tag{4}
$$
by (1) and the old Hessian times $s(x)$. Primes below denote old
arclength derivatives. With unit tangent $\tau$ and signed curvature
chosen so $\nu'=-\kappa\tau$,
$$
 Q'=(1-\kappa s)\tau+s'\nu,\qquad |s'|\le C a.                    \tag{5}
$$
Indeed dot the first identity with $\nabla g_j(Q(x))$ and use (4).
Take $a_0$ small enough that $s\le r/10$, $|Q'-\tau|\le1/20$ and
the relative error in (4) is at most $1/10$.

If $|Q(x)-Q(y)|\le\rho r$, then $|x-y|\le(\rho+1/5)r$.
The old short arc has length at most $2(\rho+1/5)r$. On it the
tangent varies by at most this length times $K a_{j-1}/R$.
Consequently $Q'$ projects onto the starting old tangent (oriented
along the arc) with component at least $9/10$ and has modulus at most
$11/10$. This proves injectivity and the short joining arc estimate
for $\Gamma_j=Q(\Gamma)$. The clearance from all disks is at least
$2r$ by the displacement bound and the old clearance.

We check the two estimates involving the new weight $w_j=|\nabla g_j|$.

1. The cylinder about $Q(x)$ of horizontal and vertical radii $\rho r$
   lies in both cylinders used for (1) and the old Hessian. Thus its
   Hessian bound for $G_j$, in units $a w(x)/r$, is at most
   $2K\lambda+C$. Choose $K$ larger than $4C+10$, then take
   $\lambda<1/16$. By (4) this is enough for the required bound
   $K a w_j(Q(x))/r$.
2. Put $D=|Q(x)-Q(y)|$. For $D\le\rho R/4$, the old distance is
   at most $\rho R/2$ and the old Hessian bound along the chord,
   followed by (4), gives $w_j(Q(y))/w_j(Q(x))\le2$.
   For $D>\rho R/4$ that ratio is at most
   $8(1+(D+r)/R)^{1/2}$ by the previous weight estimate.
   This is at most $4(1+D/r)^{1/2}$ on taking $\lambda$ sufficiently
   small depending only on $\rho$ (square and use $D/R>\rho/4$).

These comparisons control accumulation from distant parts of the
curve even when the minimum weight decreases across generations.

## 5. Expansion on every cell and transport of arclength

Write $J=|Q'|$. The exact formula in (5), for the above small
parameters, gives
$$
  1-|\kappa s|+\tfrac14 |s'|^2
      \le J\le 1+|\kappa s|+2|s'|^2,\qquad
  |\kappa s|\le C K\lambda a^2 .
$$
Here we used $a_{j-1}\le2a$. On each old cell $I$ of length $h$,
Cauchy-Schwarz from the midpoint to one endpoint in (3) gives
$$
 \frac{1}{h}\int_I |s'|^2
 \ \ge\ \frac{2}{h^2}\left(\frac{m a r}{4}\right)^2
 \ \ge\ \frac{m^2 a^2}{32 H^2}.
$$
Fix $\lambda$ small enough that $CK\lambda\le m^2/(256H^2)$.
Consequently for some fixed $c_*>0,C_*<\infty$,
$$
  1+c_* a^2 \ \le\ \frac{{\rm length}(Q(I))}{h}
                 \ \le\ 1+C_* a^2.                             \tag{6}
$$
This proves the remaining length hypothesis. Pointwise expansion
by $Q$ need not hold. On each cell use the orientation-preserving
constant-speed parametrization of $Q(I)$ with the same endpoints.
Together these give a homeomorphism $T_j:\Gamma\to\Gamma_j$.
Its length ratios on **all** subarcs lie in (6), by splitting at cell
boundaries. Since $|J-1|\le C a^2$, the arclength difference along
$Q(I)$ between $Q(x)$ and $T_j(x)$ is at most $C a^2 h$. Decreasing
$a_0$ after fixing $H$ ensures
$$
 |T_j(x)-x|\le r/10,\qquad w_j(T_j(x))\le 2w(x).                 \tag{7}
$$
For the weight claim, use (4) and the old Hessian on the segment
from $x$ to $Q^{-1}T_j(x)$, whose length is at most $2Hr$ because
both points belong to the same cell.

To summarize the constants, first fix $\psi,\rho$, then $H$ by
(2)–(3). The estimates for the kernel use only disk clearance,
packing and the displayed inductive bounds. Choose $K$ for the
Hessian step. Choose $\lambda$ to satisfy the scale, weight and
curvature-loss restrictions, with $\lambda<1/16$. In bounding the
constants in (3)–(5) one only uses $K a_0\le1/100$ and the preliminary
scale separation, so there is no dependence on an inverse power of
$\lambda$. Finally take $a_0$ sufficiently small (including for the
estimates below) and $r_0<\min(10^{-3},a_0)$. The induction now runs
indefinitely. By (7) all curves and disks lie in $3/4<|X|<5/4$.


## 6. The infinite sum and the influence of smaller disks

Let $f=\sum f_j$. All supports are disjoint and $\max_{\Gamma_{j-1}}w
\le 2^{j-1}$ by (7). Thus the data converge uniformly, with a
continuous compactly supported sum, and
$$
 u=u_0-P_z*f
$$
is real harmonic in the upper half-space and continuous up to the
plane, with value $-f$. Indeed $P_z$ is harmonic for $z>0$, integrates
to one and is an approximate identity. Let $G_\infty=u/z$ for $z>0$.
The maps $T_n\circ\cdots\circ T_1$ converge uniformly to a continuous
map $T_\infty$ on the initial circle by (7). Let $E$ be its compact
image. An image point at generation $n$ moves by at most
$r_{n+1}/(10(1-\lambda))$ in all subsequent steps. In particular $E$
is disjoint from every closed disk.

We need estimates with the old weight at two distinct locations.
At step $j$ retain the notation of Section 2. Consider either

* $x=x_i$, $X\in D_i$ and $0\le z\le r$, or
* any $x\in\Gamma$, $|X-x|\le r$ and $z=r$.

For $\ell\ge1$, $s=r_{j+\ell}$, we claim
$$
 \left|D^k\frac{P_z*f_{j+\ell}}{z}(X)\right|
 \le C a\,2^\ell w(x)\,s^2 r^{-1-k},\qquad k=0,1,2.              \tag{8}
$$
Here the quotient is extended off its support at $z=0$.
Each future sample $y\in\Gamma_{j+\ell-1}$ has an ancestor
$y_0\in\Gamma$ within $r/(10(1-\lambda))$ by (7). Hence
$$
 w_{j+\ell-1}(y)\le 2^\ell w(y_0)
 \le C\,2^\ell w(x)(1+|y-x|/r)^{1/2}.
$$
For every $Y$ in its disk, $|X-Y|+z\ge c(r+|y-x|)$. For large
$|y-x|/r$ this follows by the triangle inequality. For bounded
ratios use, in the first case, the distance $3r$ from $D_i$ to
$\Gamma$, the ancestor displacement and $|Y-y|\le(9/2)s$.
In the second case use $z=r$. In the dyadic range
$T\le1+|y-x|/r<2T$ at most $C(Tr/s)^2$ future samples occur.
The bound follows by multiplying this by the mass bound
$C a\,2^\ell w(x) T^{1/2}s^4$ and the kernel derivative bound
$C(Tr)^{-3-k}$, then summing. Thus the whole future contribution
is bounded by
$$
 C a w(x) r^{1-k}\sum_{\ell\ge1}(2\lambda^2)^\ell.
$$
Over each data disk there is uniform positive distance from all
later disks, so the quotients from later stages are smooth there
through $z=0$ by the integral formula. This controls the change
after the generation at which the disk was introduced.

## 7. Lifting the boundary

Fix a disk $D_i$ of step $j$. On the column $X\in D_i,\ 0\le z\le r$
write
$$
 u=zB-V,\qquad
 V=P_z*\big[a r^2 w(x_i)\psi((\cdot-c_i)/r)\big].
$$
Here $B$ includes the old $G$, all other bumps of this generation
and all later bumps. Write $w_i=w(x_i)$. Taylor's theorem at
$(x_i,0)$, using $G_z(x_i,0)=0$ and $g(x_i)=0$, gives
$$
 G(X,z)=w_i\,\nu(x_i)\cdot(X-x_i)+O(K a_{j-1}w_i r^2/R).
$$
The scalar product lies in $[7r/2,9r/2]$.
By (1) with the own bump removed, (8), and the old Hessian,
$$
 B\ge 3rw_i,\quad |DB|\le C w_i,\quad |B_z|\le C a w_i,
 \qquad |D^2B|\le C a w_i/r.                                   \tag{9}
$$
Constants here may depend on the fixed $K$. For $B_z$ use evenness
of the old quotient and $a_{j-1}\le2a$.

The scaled estimates for the single bump are
$$
 |D^k V|\le C a w_i r^{2-k},\qquad 0\le k\le2.
$$
Indeed, the unit extension has bounded tangential derivatives by
convolution. For its first normal derivative subtract the constant
value of the data in the integral against $\partial_zP_z$ (integral
zero), and also the linear Taylor term on the centered unit disk
(odd integrand). The bound $|\partial_zP_z(Y)|\le C|Y|^{-3}$
is integrable against the quadratic remainder there and bounded
data outside. Apply the same argument to first tangential derivatives.
Harmonicity supplies the second normal derivative. Smoothness up
to the plane also follows directly by Fourier inversion with multiplier
$e^{-z|\xi|}$ and rapidly decreasing transformed data.

For small $a_0$, (9) implies $\partial_z u\ge2rw_i$ on this column.
At $z=0$ we have $-a r^2 w_i\psi((X-c_i)/r)\le0$. Therefore a
unique root $z=b(X)$ in $[0,r]$ exists, with
$$
  0\le b\le a r,\qquad |Db|\le C a,\qquad |D^2b|\le C a/r.       \tag{10}
$$
For the derivative bounds, at the root $|u_X|\le C a r w_i$,
$|u_{XX}|\le C a w_i$, and $|u_{Xz}|+|u_{zz}|\le C w_i$.
Differentiate $u(X,b(X))=0$ twice and use the lower bound for $u_z$.
The implicit function assertion at $z=0$ follows equally by
extending the smooth functions locally to negative heights up
to the order needed (a Taylor extension in $z$ suffices).
The root is zero in a collar of the disk rim.

Use these roots in every disk and set $b=0$ elsewhere. The resulting
graph is Lipschitz with constant $\le C a_0$. Each single disk
function extended by zero has this bound, and $b$ is their supremum
together with zero. At all points of its graph $u=0$, including on
the plane outside the disks. In particular $b=0$ on $E$.

## 8. True interior contacts in a bounded domain

For definiteness use the open unit neighborhood in $\mathbb R^3$
of the closed solid cylinder $\{|X|\le4,\ 1\le z\le4\}$.
Its boundary is $C^{1,1}$ (flat caps and side joined by circular
roundings). Replace the flat bottom by $z=b(X)$, equivalently
intersect with $z>b(X)$. This gives a bounded connected Lipschitz
domain $\Omega$ and preserves $C^1$ regularity whenever $b$ is $C^1$.
The ball of radius 2 at the origin sees just this graph. Take it
for the patch, and take $K_0=E\times\{0\}$ as the compact subset.

For any $p\in E$, follow a preimage on the initial circle to
$x\in\Gamma_{j-1}$. We have $|p-x|\le r/(10(1-\lambda))$.
Use the segment
$$
 (x+t\nu(x),r),\qquad -r\le t\le r .
$$
It misses all earlier and current disks in projection by the
clearances. Later lifts have height $<r$ by (10). Hence the segment
lies inside $\Omega$. At its endpoints, by the old Taylor estimate,
(1) and (8),
$$
 G_\infty(x\pm r\nu(x),r)
   =\pm r w(x)+O(K a_{j-1} w(x)r^2/R)+O(a r w(x)).
$$
For the same sufficiently small $a_0$ these values have opposite
signs at every step. In particular $u$ is nontrivial. An interior
zero lies on each segment and these segments approach $(p,0)$.
This proves that $K_0$ lies in the required contact set.

## 9. Counting mass on short arcs

Push normalized arclength on $\Gamma_0$ forward by $T_\infty$ to
a probability measure $\mu$ on $E$. Put
$$
 L_n^-=\prod_{j=1}^n(1+c_* a_j^2),\qquad
 L_n^+=\prod_{j=1}^n(1+C_* a_j^2).
$$
For $0<t\le\rho r_0/8$ choose $n\ge0$ by
$$
 \rho r_{n+1}/8<t\le\rho r_n/8.
$$
Points ultimately in any disk of radius $t$ have stage-$n$ images
at pairwise distance at most $2t+2r_{n+1}/(10(1-\lambda))$.
This is at most $\rho r_n$ by the scale restrictions, and at most
$C_\rho t$ even when $t$ is close to the lower end of its range.
Fixing one of these images and using the short joining arc estimate
puts all of them in an intrinsic interval of length at most
$4C_\rho t$ on $\Gamma_n$. Its preimage on the circle under the
finite composition has length at most $4C_\rho t/L_n^-$ by (6).
Thus
$$
 \mu(B(y,t))\le C t/L_n^- \quad\text{uniformly in }y.             \tag{11}
$$
This argument needs no inverse to the limiting map. Conversely
$\Gamma_n$ has length at most $2\pi L_n^+$ and $E$ lies within
$C_\rho t$ of it. Covering arcs of length at most $t$ and subdividing
the enlarged disks in the plane gives
$$
  N_t(E)\le C L_n^+/t,                                           \tag{12}
$$
where $N_t$ counts size-$t$ covering squares, with the same bound
up to constants for a fixed grid.

## 10. Continuous normals and a critical-dimensional obstruction

Take $a_j=a_0/\sqrt{j+1}$, with $a_0$ small enough for the estimates
above and for $C a_0<\varepsilon$ in (10). The graph functions
truncated to finitely many generations are $C^1$, since each lift
for the final harmonic function has a zero collar. They and their
gradients converge uniformly by disjointness and (10). Hence $b$ is
$C^1$ on the entire plane, including the accumulation set.

For a single disk function extended by zero the gradient difference
across distance $t$ is bounded by $C a_j\min(1,t/r_j)$ by (10).
At most two such terms contribute at two points. For
$r_{n+1}<t\le r_n$, terms with $j>n$ are bounded by $C a_n$.
For $j\le n$ use
$$
  (a_j/a_n)(t/r_j)\le (2\lambda)^{n-j}\le 1 .
$$
As $\log(e/t)$ is at most $C(1+n)$, this proves the asserted
modulus. No Dini hypothesis enters the construction.

Now $\sum a_j^2=\infty$ and $\log(1+v)\ge v/2$ for small positive
$v$, so $L_n^-\to\infty$. In particular (11) gives
$$
  \lim_{\delta\downarrow0}\ \sup_{0<t\le\delta,\,y}
                   \mu(B(y,t))/t=0.                              \tag{13}
$$
For any set of finite $\mathcal H^1$ measure take covers of diameters
at most $\delta$ with uniformly bounded total diameter. Enclose the
covering sets in balls of radius their diameter, ignoring singleton
sets which have zero mass by (11). Equation (13) shows that the set
has $\mu$-outer measure zero. This also holds for every countable
union of such sets. Since $\mu(E)=1$, $E$ cannot have sigma-finite
$\mathcal H^1$. In particular it cannot be covered, even up to a
null set, by countably many Lipschitz images of subsets of the line.
Indeed each such image splits into countably many finite-length
pieces by restricting the parameter to bounded intervals.

On the other hand $L_n^+\le C(n+1)^{C_*a_0^2}$ by summing the
harmonic series, and $n=O(1+\log(1/t))$ for the index in Section 9.
Thus (12) gives upper box dimension at most one. The infinite length
gives Hausdorff dimension at least one. Both dimensions of $K_0$ are
therefore exactly one. This assertion concerns the exhibited compact
subset. It leaves PC-6788 about a universal upper bound for the whole
contact set on compact patches open.

For $d>3$ one can extend $u$ and the graph constantly in the extra
variables in the patch. Use a rounded cylinder with horizontal base
a $(d-1)$-ball of radius 4, multiplying the graph by a smooth cutoff
in the extra coordinates equal to one through radius 2 and zero from
radius 3 on. Its support is inside the flat base as
$(5/4)^2+3^2<16$. The harmonic function is independent of the extra
variables and vanishes on the required radius-2 patch. Take the
product of $K_0$ with a closed extra ball of radius $1/4$. The same
sign test holds. Multiplying $\mu$ by normalized volume on that ball
gives mass uniformly $o(t^{d-2})$ on $t$-balls. The covering argument
then excludes sigma-finite $\mathcal H^{d-2}$, while the product
cover gives upper box dimension $d-2$. Thus the obstruction works
in every requested dimension.
