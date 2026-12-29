# Part II. A third-order test at a single cut

Use [Part I, §§1–2](proof.md), including its normalization $t=\log(1+r)$ and its assumption of strictly positive principal curvatures. All operators are pulled back to one smooth two-sphere. Use real functions and the ordinary real integral pairing, with measure indicated. Put $B_t=h^{-1}D_t$, $b_t=\kappa/h$, and let $U(t,s)$ solve $\dot V=-B_t V$, $U(s,s)=I$. In particular $B_t$ is positive self-adjoint for $dm_t=h\,d\mu_t$.

**Theorem.** The following properties of the **initial** surface are equivalent.

1. It is a Euclidean sphere, up to translation and radius.
2. Its scalar-flat continuation mass for positive $p$ is a polynomial of degree at most two in $v=1-p$, allowing an arbitrary nonlocal bilinear form.
3. For every smooth real $f$, the third derivative at $\epsilon=0$ of $\mathcal M_0(\epsilon f)$ is zero.
4. The same cubic test holds just for strictly positive $f$ for which every sufficiently small $\epsilon>0$ admits a smooth time-symmetric nonnegative-scalar-curvature filling with the stated boundary data.

Condition 4 can use right Taylor coefficients. No uniform lower bound on the permissible $\epsilon$ across directions is required. (1) implies (2) by [the round law](proof.md), and (2) implies (3) implies (4).

## 1. The first three coefficients

Define $L_s$ by
$$
 (f,L_s g)_{m_s}=2\int_s^\infty e^{t-s}
       \int\kappa_t (U(t,s)f)(U(t,s)g)\,d\mu_t\,dt. \tag{9}
$$
It is a bounded positive self-adjoint operator, by the estimates below. Define $T_t=A_t L_t-\kappa_t$ with the last term acting by multiplication. For $V(t)=U(t,s)f$ we claim
$$
 8\pi e^{-s}\mathcal M_s(\epsilon f)=
 \epsilon\int f\,dm_s-\frac{\epsilon^2}2(f,L_s f)_{m_s}
       +\epsilon^3 C_s(f)+O_f(\epsilon^4),
$$
$$
 C_s(f)=\int_s^\infty e^{t-s}\int (T_t V(t)) V(t)^2\,d\mu_t\,dt. \tag{10}
$$

Indeed, write $v=\epsilon V+\epsilon^2 W+O(\epsilon^3)$ along the continuation. From (3),
$$
 W(t)=-\int_s^t U(t,\tau)h_\tau^{-1}A_\tau (V(\tau)^2)\,d\tau .
$$
In (4) the cubic term of the loss is $\kappa(2VW+V^3)$. Insert $W$, reverse the order in the mixed term, and use (9) with the data $V(\tau)$ and $h_\tau^{-1}A_\tau(V(\tau)^2)$. This gives the integral of $(L_\tau V) A_\tau(V^2)$ in $d\mu_\tau$ with **positive** sign in the mass. Move $A_\tau$ across in this same measure. The other term contributes $-\kappa V^3$, proving (10). The finite-parameter estimates in Part I justify Taylor expansion. For the double integral the factors at large times are bounded by constants times $e^{t-s}e^{-(t-s)}e^{-(t-\tau)}e^{-2(\tau-s)}$, integrable on $s\le\tau\le t$.

## 2. Why the operator in the cubic term is smoothing

We need two estimates. For any fixed $0<\delta<1$ there is a uniform bound
$$
 \|T_t y\|_{L^2}\le C_\delta\|y\|_{H^{-\delta}}. \tag{11}
$$
For smooth $f$, $T_t U(t,0) f$ is continuous into $C^0$ at $t=0$ and bounded by $C_f e^{-t}$ there and thereafter. The Sobolev norms here can use the unit sphere metric. Equivalence with the normalized leaf norms is uniform.

Here are details of the parabolic estimates used in proving these statements. Write $U(t,s)^\dagger$ for the adjoint from $L^2(dm_t)$ to $L^2(dm_s)$. Propagating backward a time $d=t-s$, its generator in reversed time is
$$
 -B+(2b-1)I=h^{-1}\Delta_{g_t}-I
$$
with the coefficients at the running time. This follows by differentiating the moving pairing. Both propagators are uniformly bounded on any fixed Sobolev order for $0\le d\le1$ and gain $\ell\ge0$ spatial derivatives with cost $C d^{-\ell/2}$ for $0<d\le1$. To recall the proof, for nonnegative integral $j$ differentiate in a fixed smooth background connection and integrate by parts. Uniform ellipticity and uniform coefficient bounds give
$$
 \partial_d\|y\|_{H^j}^2+c_j\|y\|_{H^{j+1}}^2\le C_j\|y\|_{H^j}^2 .
$$
The terms with one top derivative are absorbed by Cauchy's inequality. Integrating first and using propagation from a time in the middle half where the higher norm is bounded by its average gives the one-derivative estimate. Split intervals and interpolate for higher and fractional gains. Duality using the other propagator gives negative orders, with the smooth positive densities harmless. For a gain across zero split the interval at half time. For $d\ge1$ the bound between any two fixed orders is $C e^{-d}$. Smooth at both ends on fixed subintervals and in the middle use the maximum principle with potential $-2b=-1+O(e^{-t})$ for $U$, and $-1$ for the adjoint. This also proves convergence in (9).

Compare $L_t$ with the generally nonsymmetric operator $P_t=B_t^{-1} b_t=D_t^{-1}\kappa_t$. Differentiating
$e^{t-s}(U(t,s)f,P_t U(t,s)g)_{m_t}$ gives the pairing with operator
$$
 2bP+\dot P-BP-PB=-2b+\mathcal R,\qquad
 \mathcal R=2bP+\dot P-B^{-1}[b,B].
$$
Here $[b,B]=bB-Bb$, and multiplication order matters. Since the pairing vanishes at infinity, integration gives
$$
 L_s=P_s+\int_s^\infty e^{t-s} U(t,s)^\dagger\mathcal R_t U(t,s)\,dt. \tag{12}
$$
All coefficients are smoothly bounded with time derivatives by Part I. The positive lower bound for $\kappa$ and elliptic regularity give uniform gains of two derivatives for $P$ and $\dot P$ (differentiate the inverse). The commutator is of order at most one. Thus $\mathcal R:H^j\to H^{j+1}$ uniformly. For any fixed $j$, the integral remainder maps $H^j$ to $H^{j+2+\delta}$ uniformly. Use the gain $1+\delta$ on the adjoint at short times, costing $d^{-(1+\delta)/2}$, and the two exponential bounds at long times. Finally
$$
 A P-\kappa=-\kappa D^{-1}\kappa .
$$
Consequently $T_t:H^j\to H^{j+\delta}$, proving (11) at $j=-\delta$. The integral (12) with fixed elapsed time is strongly continuous on smooth data by finite-time parabolic dependence, with integrable majorants as above. Taking large $j$ gives the claimed continuity and bound on smooth inputs. Neither a symbol expansion nor symmetry of $P$ is assumed.

## 3. Localizing two factors while leaving the third arbitrary

First suppose (3) of the theorem holds, i.e. $C_0$ vanishes identically. In a coordinate disc take a real smooth compactly supported $\phi$. Write
$$
 g_n=\phi\cos(n x^1),\quad q=|dx^1|^2_{g_0}/h_0,\quad
 G_n(t)=U(t,0)g_n,\quad F(t)=U(t,0)f
$$
for any fixed smooth $f$. Extend the oscillatory data by zero. On the support $q$ is strictly positive. The coefficient of $\eta^2$ in $C_0(f+\eta g_n)$ gives
$$
 0=\int_0^\infty e^t\int
 \big[(T_t F)G_n^2+2(T_t G_n)G_n F\big]\,d\mu_t\,dt . \tag{13}
$$
The following bounds are uniform in $n\ge1$:
$$
 \|G_n(t)\|_2\le C\min(1,n^{-2}/t)\quad(0<t\le1),\qquad
 \|G_n(t)\|_2\le C n^{-2}e^{-t}\quad(t\ge1).
$$
Indeed two integrations by parts against an $H^2$ test give $\|g_n\|_{H^{-2}}\le C n^{-2}$, so §2 applies. For any bounded interval of $\lambda\ge0$ one also has
$$
 G_n(\lambda/n^2)=\phi e^{-\lambda q}\cos(n x^1)+O_\lambda(n^{-1})
 \quad\text{in }L^\infty . \tag{14}
$$
Insert $\phi e^{-n^2 t q}\cos(nx^1)$ into $\partial_t+B_t$ for $0\le t\le\lambda/n^2$. The principal terms cancel except for an $O_\lambda(n^2 t)$ coefficient change. One derivative on the cosine costs $O_\lambda(n)$ and the other terms are bounded. The initial error is zero, so integration by the maximum principle gives (14).

Multiply (13) by $n^2$ and set $\lambda=n^2t$. For fixed $\lambda$, (14) gives weak convergence to zero in $L^2$, hence strong convergence to zero in $H^{-\delta}$ by compact inclusion. The second integrand tends to zero after spatial integration by (11). In the first, $\cos^2$ averages to $1/2$, $T_t F$ tends uniformly to $T_0 f$, and the measures converge smoothly. The absolute values of both spatial integrals including $e^t$ are bounded for $t\le1$ by $C_f\min(1,\lambda^{-2})$ using §2 and the displayed bounds. The part $t\ge1$ after scaling is $O_f(n^{-2})$. Dominated convergence therefore gives
$$
 0=\int_{\Sigma_0}\frac{(T_0 f)\phi^2}{4q}\,d\mu_0. \tag{15}
$$
Arbitrary support and continuity imply $T_0 f=0$ everywhere, for **all** smooth $f$.

## 4. The geometric conclusion

At time zero we now have $L=A^{-1}\kappa$. Self-adjointness of $L$ in $h\,d\mu$ and of $A^{-1}$ in $d\mu$ imply
$$
 h A^{-1}\kappa=\kappa A^{-1}h,\qquad
 (h/\kappa) A^{-1}=A^{-1}(h/\kappa).
$$
Commuting $A$ with $h/\kappa$ on smooth functions and applying to $1$ gives $\Delta(h/\kappa)=0$. Thus $H/K$ is constant on the connected surface. In the Gauss parametrization with support function $s_*(\omega)$, the position is $s_*\omega+\nabla_\sigma s_*$ and the radius tensor is $\nabla_\sigma^2 s_*+s_* I$. Its trace equals $H/K$. Hence $(\Delta_\sigma+2)s_*$ is constant, so the support function is a positive constant plus a first harmonic, exactly a translated sphere.

## 5. Physical test directions

For every smooth $f>0$ make a thin Euclidean inner parallel collar $-\ell\le r\le0$, still strictly convex. Take $v=\epsilon\chi(r) f$ with
$$
 \chi(r)=\exp\big(M r+1/\ell-1/(r+\ell)\big)\quad(r>-\ell),\qquad \chi(-\ell)=0.
$$
This is flat at the inner end, equals $1$ at the boundary and satisfies $\chi'\ge M\chi$. Extend the interior by the Euclidean metric. In (1),
$$
 S u=H\epsilon\chi' f+D_r^{\rm phys}(\epsilon\chi f)
                     +A_r^{\rm phys}z(\epsilon\chi f).
$$
The last two terms are bounded in absolute value by $C_f\epsilon\chi$ uniformly for $\epsilon\|f\|_\infty<1/2$, independently of $M$. Take $M$ larger than $C_f/\min(H f)$. This gives a smooth fill-in with nonnegative scalar curvature, positive within the open collar, and outward shape operator $(1-\epsilon f)B^0$ at its boundary.

Thus (4) of the theorem gives $C_0(f)=0$ for every strictly positive smooth $f$. For any smooth $g$, the polynomial $C_0(1+xg)$ vanishes for sufficiently small $|x|$, and its cubic coefficient is $C_0(g)$. This proves (3) and finishes the equivalence. An [independent derivation via the exact Hessian](localization.md) recovers (15) and gives a local response formula also for finite deficits. In particular, on every nonround strictly convex surface some physically realizable data have a nonzero cubic correction, even arbitrarily close to Euclidean data. The theorem excludes an exact quadratic law in the prescribed mean curvature on that fixed surface. It makes no assertion against other variables or other continuation laws.
