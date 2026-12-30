# A finite positive prefactor for the half-filled no-click determinant

Denis Titov · [PC-91461](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91461)

## 1. Result and relation to earlier work

Let $S(T)$ be the switched no-click probability of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14271), with the stated hopping and detector strength 2. Define
$$
 ae^a=4T,\quad a>0,\quad r=a/T=4e^{-a},\quad
 b=\tfrac32-\log(2/\pi),\quad D_*=(1-\log(2/\pi))^2+1.
$$

**Theorem.** There is a constant $0<C_*<\infty$ such that
$$
 S(T)\sim C_* a^{-1/6}
 \exp\left[-2T+\frac4{\pi^2}
 \left(\frac{a^3}{3}+ba^2+D_*a\right)\right]. \tag{1}
$$
We establish existence, without evaluating $C_*$. This includes the limit asked in the problem,
$4[(1+\log(2\pi))^2+1]/\pi^2$.

**Prior answer.** Xinglang Zhang and Zhiqing Cui already give that limit in their [supplement, II](https://github.com/DelicateNorman/fermi-edge-power/blob/58d38b35aacfe5f3ea4f9e3cc1b67e116a5cbf0f/proof.md) to their [original note, I](https://github.com/DelicateNorman/half-filled-detection/blob/2b93282844d7513f79c44ef95c295713d97f2dd7/proof.pdf). The present claim is the refinement from a remainder $o(\log T)$ there to a converging constant after further terms are removed. In particular it retains the Barnes logarithm. It would be insufficient to use the limiting edge density in II with fixed cutoffs. The second variation on an expanding window contributes an unbounded energy.

We use the switched-to-stationary comparison of I, the circular calculation and comparison strategy of II and the uniform sine determinant theorem cited there. The new step is to follow the loop equation **under** the tilt, determine its boundary pressure by dilation, and extract the second variation with a convergent error across a growing set of scales. We give the error analysis including the removal of the cutoff inside the empty part of the limiting density.

Throughout, $X\doteq Y$ means $X-Y$ has a finite real limit as $T\to\infty$. An $O(1)$ bound alone will not be used as this relation.

## 2. Determinants and choice of scales

Let $W_t$ compress a frequency multiplier to a time interval of length $t$, and write
$$
 d_t(q)=\log\det W_t(e^q),\quad
 F_t(q)=d_t(q)-\frac{t}{2\pi}\int q,\qquad
 D(q)=\frac1{8\pi^2}\iint_{\mathbb R^2}
              \frac{(q(x)-q(y))^2}{(x-y)^2}\,dx\,dy.
$$
Translation of the time interval is immaterial. In frequency we use the unitary Fourier image $\mathcal P_t$ of the centered interval. By I §§1–3, in particular its positive finite ratio limit (4), after reversing frequency,
$$
 \log S(T)+2T\doteq F_T(f),\quad
 f(u)=4\log\frac{u}{2+\sqrt{4-u^2}}\quad(0<u<2)
$$
with $f=0$ elsewhere. We need the ratio limit here since the switch-on can affect the prefactor.

Use the comparison step $g=-4a{\bf1}_{(0,1)}$. For $t\sim T$ we have
$$
 \tfrac12 F_t(g)=z^2(\log t-\log z+3/2)-\tfrac16\log z+c_B+o(1),
 \qquad z=2a/\pi . \tag{2}
$$
Indeed [Bothner–Deift–Its–Krasovsky, Theorem 1.2](https://arxiv.org/pdf/1512.02883) applies at sine parameter $t/4$, thinning parameter $2a<(t/4)^{1/3}$. The bulk-subtracted half is $z^2\log t+\log[G(1+iz)G(1-iz)]+o(1)$. Use the [Barnes expansion](https://dlmf.nist.gov/5.17#E5) and Stirling's formula. The constant $c_B$ is independent of $t,T$.

Fix $R=a^6$. Use a smooth function $\chi$ equal to 1 up to 1 and to 0 from 2 on, with values between zero and one. For $x>0$ put
$$
 \chi_R(x)=\chi(\log x/\log R),\quad H(x)=4\chi_R(x)\log x,\qquad
 h(x)=\kappa(x) H(x),
$$
where $\kappa$ is smooth, zero up to $1/4$ and one from $1/2$ on, in $[0,1]$. Extend $h,H$ by zero to $x\le0$. The derivatives of $h$ satisfy $|x^j h^{(j)}|\le C_j$ for $j\ge1$, uniformly, even in the taper from $R$ to $R^2$. For any such profile write $h_r(u)=h(u/r)+h((1-u)/r)$, and similarly for others. In §§3–5 let
$$
 t=T+O(\log R/(Rr)),\qquad \lambda=tr=a+O(\log R/R),\qquad
 w=\exp(g+s h_r),\quad 0\le s\le1 .
$$

## 3. A loop equation with the pressure determined to high precision

The weighted projection onto $\sqrt w\,\mathcal P_t$ has intensity (diagonal) $p_w(u)$, in units of Lebesgue measure. Put $\rho_s(x)=p_w(rx)/t$. On $0<rx<1$,
$$
 0\le \rho_s(x)\le C. \tag{3}
$$
Indeed $w(u)/w(v)\le C(1+|u-v|/r)^C$ for $0<u<1$ and all $v$, by integrating the derivative bound within the step and using $w(v)=1$ outside. A kernel $tK(t\,\cdot)$ with smooth compactly supported Fourier cutoff equal to one on the time window after scaling reproduces $\mathcal P_t$. Weighted Cauchy–Schwarz bounds the squared evaluation norm times $w(u)$ by $\int t^2 |K(t(u-v))|^2 w(u)/w(v)\,dv\le Ct$. This is (3).

Let $p$ be the positive jump magnitude $1-e^{-4a}$ times the unweighted squared evaluation norm for the $w$-norm at either endpoint. They agree by symmetry. Write the normalized Cauchy transform as
$$
 G_s(\zeta)=-i/2+\int_{\mathbb R}\frac{\rho_s(x)-1/(2\pi)}{\zeta-x}\,dx,
 \qquad \Im\zeta>0,
$$
and use conjugate values below. For fixed parameters the excess is integrable. In fact the projection kernel for evaluation in the weighted norm uses the inverse of the compressed weight. Its difference from identity in that inverse is trace class, hence the diagonal difference is integrable by spectral decomposition. Multiplication by $w$ adds a compactly supported bounded term. In particular $\Im G_s<0$ above the line.

For $|\zeta|\le 20R^2$ in the upper half-plane, put
$$
 \alpha=8/\pi,\qquad G_0^*(\zeta)=-\frac i2\sqrt{1-\alpha/\zeta},
 \qquad
 J_s(\zeta)=\int_0^\infty h'(x)\rho_s(x)
             \left(\frac1\zeta-\frac1{\zeta-x}\right)\,dx .
$$
The square root is principal. The equation we use is
$$
 G_s^2=(G_0^*)^2+\frac{s}{\lambda}J_s+
 O\left(\frac1{a^2|\Im\zeta|^2}
 +\frac{\log a}{a^7|\zeta|}+e^{-a/2}(1+|\zeta|^{-1})\right). \tag{4}
$$

**Derivation.** We detail the modifications to II §§2–3. First at fixed parameters use $n$ consecutive Fourier modes on a circle of length $D_n=2\pi n/t$ with the step in its interior. Write $q=\pi/D_n$ and $Y(u)=q\cot q(r\zeta-u)$. The probability law has density proportional to the squared trigonometric Vandermonde times the product of $w$ at its points. Its normalization ratio is the compressed determinant. Let $p_n$ be the analogous endpoint jump times evaluation. Integration by parts on the smooth intervals gives
$$
 \mathbb E\Big(\sum_i Y(u_i)\Big)^2+(nq)^2
 =p_n[Y(0)-Y(1)]-s\int h_r'(u)Y(u)p_{w,n}(u)\,du . \tag{5}
$$
Indeed a derivative of $Y$ gives $q^2+Y^2$ and a pair gives $2(q^2+Y(u_i)Y(u_j))$. The last term comes from differentiating the continuous tilt inside the step. Orthogonalizing the weighted modes gives a projection process. The absolute variance (expectation of the squared modulus after centering) of the sum is the squared Hilbert–Schmidt norm of the part of multiplication by $Y$ from that projection to its orthogonal complement, by the two-point determinant. This part has rank at most one by division of polynomials in the circular coordinate by the linear denominator of $Y$. Hence the absolute variance, which also bounds the modulus of the second centered moment, is at most $(q+1/(r|\Im\zeta|))^2$.

For clarity the passage $n\to\infty$ need not be uniform in $a$. After removal of a phase the unweighted kernels are $\sin(t(u-v)/2)/(D_n\sin(q(u-v)))$. On compact sets they converge uniformly to the line projection. The inverses on the mode spaces are bounded by $1/\inf w$ at fixed parameters. Equivalently expand the inverse in powers of the compression of $1-w$ (here $0<w\le1$), with ratio at most $1-\inf w$. Each evaluation term then converges by compact integration. The excess intensities have uniformly bounded absolute integrals at fixed parameters by the same trace bound as on the line, since the trace of the compressed $1-w$ is $t\int(1-w)/(2\pi)$. Thus the tails of the cotangent integral of the excess vanish uniformly by the inverse distance bound on centered circles. The constant part contributes $-i/2$ after division by $t$. This proves convergence of the normalized mean to $G_s$, as well as convergence of the endpoints and tilt integrals. The variance bound controls the difference of the mean square and square of the mean even for complex $Y$.

It remains to determine $p$. For the fixed log weight $l=g+s h_r$ the function $u\mapsto d_u(l)$ is concave. For two time intervals the log determinants obey submodularity by the positive Schur complement inequality on the common part and the two differences. This follows first on finite dimensional subspaces of the three pieces, then by trace-norm approximation of the compressed perturbation of identity. Translation invariance gives midpoint concavity, and continuity follows for example by rescaling the interval. For $u\in[t/2,2t]$,
$$
 d_u(l)=\frac u{2\pi}\int l+O(\operatorname{poly}(a)).
$$
In this proof $\operatorname{poly}(a)$ denotes a bound by some fixed power of $1+a$. Use (2) and interpolate in $s$: the derivative is the integral of $h_r$ against the intensity by the Gram inverse formula, bounded by (3) times $O(u R^2r\log R)$. The same estimate applies to the change of bulk. Secants thus give $t\,\partial_t d_t(l)=-2at/\pi+O(\operatorname{poly}(a))$.

Equivalently differentiate $d_t(l(\cdot/b'))=d_{b't}(l)$ at $b'=1$. The derivative exists: the compressed weight is an integral of continuous rank-one kernels so moving the right endpoint gives the corresponding signed jump in trace norm. The derivative there contributes $-p$. The two tilt terms, using reflection, contribute $s t\int h'(x)(1-2rx)\rho_s(x)\,dx$. Hence
$$
 p/t=2a/\pi+s\int h'(x)\rho_s(x)\,dx+O(\operatorname{poly}(a)/t). \tag{6}
$$
In (5) divided by $t^2$ the left tilt gives $-(s/\lambda)\int h'\rho_s/(\zeta-x)$ and the left jump gives $p/(t\lambda\zeta)$. The two remote terms are exponentially small by separation and (3). Equations (5)–(6), including the variance error, give (4). The subtraction in $J_s$ will matter at large $\zeta$.

## 4. Integrated response on the expanding patch

Define $\rho(x)=(2\pi)^{-1}\sqrt{(1-\alpha/x)_+}$ for $x>0$. For a function $A$ on the two half-planes with conjugate symmetry use the pairing
$$
 [A,\phi]=-\frac1\pi\iint \partial_{\bar\zeta}\widetilde\phi(\zeta) A(\zeta)\,d^2\zeta .
$$
Here a smooth compact test is extended by the Taylor polynomial in the imaginary direction to high order with a vertical cutoff. For transforms such as $G_s$ this pairs with $\rho_s$ by Cauchy–Green, including the constant part by the jump formula. For $G_0^*$ it pairs with $\rho$ on the positive line by boundary values. For analytic functions with locally integrable boundary singularities below, integration on each half-plane gives the density $-\Im A(x+i0)/\pi$ on the support of the test. In estimates with a nonanalytic error we simply use the displayed integral with a specified extension.

Let $J_*$ be $J_s$ with $\rho_s$ replaced by $\rho$, and
$$
 A_R=J_* /(2G_0^*).
$$
We prove, uniformly in $s$ and the indicated $t$,
$$
 \lambda\int h(x)(\rho_s(x)-\rho(x))\,dx
          =s[A_R,h]+o(1). \tag{7}
$$
The estimates below justify expansion through the soft edge $x=\alpha$ without assuming pointwise asymptotics on the real axis.

**Test estimates.** Use a smooth dyadic partition of the positive line. A test on scale $d$ is supported in $[d/2,2d]$ with rescaled derivatives through order $p+1$ bounded by $M$. At $\zeta=u+iv$ with $\tau=|v|/d\le1$ the extension with the same horizontal support satisfies $|\partial_{\bar\zeta}\widetilde\phi|\le C_p M\tau^p/d$. This follows by using $\sum_{j=0}^p (iv)^j\phi^{(j)}(u)/j!$ times a cutoff equal to one near zero. Each pairing is thus bounded by $C_p M d$ times the integral of $\tau^p$ times a horizontal supremum. Use first $p=12$, scales from a fixed positive lower bound to $4R^2$, and write $L_1=1+\log a$. By (3),
$$
 |J_s|\le C L_1/(d\tau),\qquad
 |G_s^2-(G_0^*)^2|\le C L_1/(ad\tau^2) .
$$
For $\tau\ge a^{-1/6}$, $|G_0^*|\ge c\sqrt\tau$ on this range, so the relative squared error is small uniformly. The square root is the nearby branch. Indeed at $\tau=1$ the indicated root has imaginary part uniformly negative, and continuity along the vertical segment prevents changing branch. Therefore
$$
 |G_s-G_0^*|\le C L_1/(ad\tau^3).
$$
For $d\ge 8(1+\alpha)$ the same bound holds at all $\tau>0$ by dividing the difference of squares by $G_s+G_0^*$, whose imaginary part is bounded away from zero in magnitude. At remaining bounded scales and $\tau<a^{-1/6}$, (4) gives the crude bound $|G_s|+|G_0^*|\le C L_1/\tau$. Integration proves
$$
 \left|\int\phi(\rho_s-\rho)\right|\le C M L_1/a . \tag{8}
$$
The compact range here and below may start at $d=1/16$.

**Replacing the density in the correction.** Apply (8) on the integration scales $e$ of $h'$ to the test $h'(x)(1/\zeta-1/(\zeta-x))$ times a partition element. Its rescaled derivatives through order 13 are bounded by $C/(d^2\tau^{14})$ for $e\le d$ and $C/(ed\tau^{14})$ for $e>d$. This uses the factor $x$ in the subtracted kernel and $|x h'(x)|\le C$, with the corresponding derivative bounds. For $e$ much larger than $d$ one uses $|\zeta-x|\gtrsim e$. Summing yields
$$
 |J_s-J_*|\le C L_1^2/(a d^2\tau^{14}). \tag{9}
$$

Now expand using (4), (9) and
$2G_0^*(G_s-G_0^*)=G_s^2-(G_0^*)^2-(G_s-G_0^*)^2$.
For $\tau\ge a^{-1/6}$ and also for all $\tau$ on the large scales as above, this gives
$$
 \left|G_s-G_0^*-\frac{s}{\lambda} A_R\right|
 \le C\left(\frac{L_1^2}{a^2 d^2\tau^{16}}+
           \frac{L_1}{a^7 d\tau}+e^{-a/3}/\tau\right).
$$
On the small remaining strip of bounded scales the three terms together are bounded crudely by $C L_1/\tau^2$. Use $p=32$ on the pieces of $h$, with $M\le C L_1$. The strip costs $O(aL_1^2 a^{-31/6})$ after multiplication by $\lambda$. The main estimate costs $o(1)$ even after summing over $O(L_1)$ scales ($d\le4a^{12}$). This proves (7).

**Inner logarithm.** In the smaller interval $0<x<1/8$, $J_s$ is analytic across the real line and real there. Both $G_0^*$ and $J_s/(2G_0^*)$ continue across it with real boundary values, so their pairings there vanish. We record the needed estimate
$$
 \lambda\int_0^{1/2}(1+|\log x|)\rho_s(x)\,dx=o(1). \tag{10}
$$
First take compact subintervals of $(0,\alpha)$ away from zero, with a smooth nonnegative majorant for the part from $1/32$ to $1/2$ supported inside the gap. There $A_R$ also has zero pairing: $h'\rho$ vanishes on the gap. The estimates proving (7) for this fixed test apply directly.

For shells $a^{-3/2}\lesssim d\le1/16$, $|G_0^*|\asymp d^{-1/2}$, $|J_s|\le C L_1/d$. At $\tau\ge a^{-1/6}$ the relative squared error is $O(L_1/a+1/(a^2 d\tau^2))=o(1)$, with the nearby branch selected as before. Retain $J_s$ itself in the linear term. Taylor expansion in (4) bounds the error in
$G_s-G_0^*-sJ_s/(2\lambda G_0^*)$
by
$$
 C\left(\frac{L_1^2}{a^2\sqrt d}
        +\frac{1}{a^2d^{3/2}\tau^2}\right).
$$
On the omitted strip a crude bound for the three terms is $C L_1/(d\tau)$. Use nonnegative smooth shell majorants with $M=O(L_1)$ and $p=32$, taking the upper shells inside $x<1/4$. The main bounds after integration and multiplication by $\lambda$ sum to
$O(L_1^3/a+L_1 a^{-1/4})$ and the omitted strips give $o(1)$. Below the last shell (3) costs $O(L_1/\sqrt a)$. This proves (10).

**Free part of the response.** Let $A_{\rm free}$ replace both $\rho$ by $1/(2\pi)$ and $G_0^*$ by $-i/2$ in the upper half-plane formula for $A_R$, with conjugate reflection below. Since $\int h'=0$,
$$
 A_{\rm free}(\zeta)=-\frac{i}{2\pi}\int\frac{h'(x)}{\zeta-x}\,dx
 \quad(\Im\zeta>0),\qquad [A_{\rm free},h]=2D(h).
$$
Indeed the boundary density of $A_{\rm free}$ is $(2\pi^2)^{-1}\operatorname{p.v.}\int h'(y)/(x-y)\,dy$. Integration by parts after subtracting $h(x)$ gives $(2\pi^2)^{-1}\operatorname{p.v.}\int(h(x)-h(y))/(x-y)^2\,dy$. Pair with $h$ and symmetrize. We claim
$$
 [A_R,h]-2D(h)\ \text{has a finite limit}. \tag{11}
$$
On any bounded scales away from zero the difference converges in the pairing. To see this, the terms in $J_*$ involving the constant density have their $1/\zeta$ piece exactly canceled by $\int h'=0$, and the remaining tail is bounded using $|h'|\le C/x$. The nonconstant part uses $|\rho-1/(2\pi)|\le C/(1+x)$. Thus for $\tau>0$ there is pointwise convergence with polynomial domination in $1/\tau$, including the factor $1/G_0^*$.

For $d\ge 8(1+\alpha)$,
$$
 |A_R-A_{\rm free}|\le C(1+\log d)/(d^2\tau).
$$
Indeed the free integral is $O((1+\log d)/(d\tau))$, and the difference in inverse roots is $O(1/d)$. In the remaining integral use the subtracted kernel for $x\le4d$ and $O(1/d)$ for $x>4d$ with the density difference just given. Since $M\le C(1+\log d)$ for the $h$ pieces, the paired tails are bounded by a summable dyadic series $C(1+\log d)^2/d$. This proves (11). In particular the diverging half-derivative energy in the response cannot simply be dropped.

## 5. Returning to the actual logarithm

Set $\delta=a^{-3}$, $H^\delta(x)=4\chi_R(x)\log\max(x,\delta)$ for $x>0$ and zero otherwise. Write $G=g+(H^\delta)_r$ (a real log symbol, distinct from the Cauchy transforms). Then at $t=T$ or at either shifted length of §2 we have, with the **same limiting additive constant**,
$$
 \tfrac12 F_t(G)\doteq
 \tfrac12 F_T(g)+a\int_0^\infty H(x)\left(\rho(x)-\frac1{2\pi}\right)dx+D(h). \tag{12}
$$
Indeed integrate the intensity against the tilt derivative for $0\le s\le1$. By reflection the half change in $d_t$ equals $\lambda\int_0^1\int h\rho_s\,dx\,ds$. Apply (7) and (11), noting $\int_0^1 s\,ds=1/2$. On replacing $h$ by $H^\delta$ the log weight decreases only below $1/2$ in each edge coordinate. Monotonicity and the tangent lower bound from convexity of $d_t$ bound the log determinant loss by (10) times a constant. Convexity follows by Hölder in the circular integral and passage to the limit. The bulk change must still be retained. Since $\rho$ vanishes there and $\lambda\delta=o(1)$, this gives the integral in (12). Replacing $\lambda$ by $a$ costs $o(1)$ by the $O((1+\log R)^2)$ bound on that integral, and $F_t(g)-F_T(g)=o(1)$ by (2).

We next justify
$$
 F_T(f)=D(Q)-\tfrac12D(P)+\tfrac12 F_T(G)+o(1), \tag{13}
$$
where, for $\epsilon=C_0 r$ with $C_0$ fixed sufficiently large, $\Theta(u)$ is a smooth cutoff zero up to $\epsilon$, one from $2\epsilon$ on, between 0 and 1, of fixed shape in $u/\epsilon$. Use
$$
 f_*(u)=4\Theta(2-u)\log\frac{\max(u,r\delta)}{2+\sqrt{4-u^2}}
 \ (0<u<2),\quad Q=f_*\Theta,\quad P=G\Theta(u)\Theta(1-u),
$$
extending $f_*$ by zero. This comparison follows the scheme of II §§4–5. The stronger error needs the following details.

* The outer cutoff and floor give $F_T(f_*)-F_T(f)=o(1)$. For the outer cutoff the positive weight increment divided by the initial weight is $O(\sqrt\epsilon)$ on a length $2\epsilon$. For the floor use the final weight, at most 16 times its global minimum on $(0,r\delta)$. Its weighted intensity is at most $16T/(2\pi)$ there by the evaluation norm. The convex tangent bound on the loss is $O(Tr\delta)$ by integration of $4\log(r\delta/u)$, justified first for bounded logs then by trace-norm convergence. Both bulk costs are $o(1)$.
* For a weight $A_0$ with compressed lower bound $cT^{-4}a^{-C}$ and increment $0\le V\le1$ on length $2\epsilon$, the relative eigenvalues of the increment beyond $C_1 a$ have sum $o(1)$, uniformly for sufficiently large $C_1$. Indeed approximate frequency restriction to this interval by Taylor expansion of the Fourier kernel about its midpoint to rank $p=\lceil C_1a\rceil$. The bound $(t\epsilon)^p/p!$ gives an arbitrarily large inverse power of $T$ for the error by choosing $C_1$. The squared Hilbert–Schmidt remainder after multiplying by $\sqrt V$ and the compressed inverse square root is bounded by $C T^4a^C t\epsilon$ times the squared kernel error. This proves the assertion by singular-value approximation. For $f$ the lower bound follows by retaining frequencies $|u|>1/T$, since at most $1/\pi$ of a unit vector's spectral mass lies in the excluded window by Cauchy–Schwarz. For the other weights it holds pointwise. This proves the outer estimate above, because each of the first $O(a)$ relative eigenvalues there is $O(\sqrt\epsilon)$ by the pointwise weight ratio and $a\sqrt\epsilon=o(1)$. Also multiplying the relative quotients by $1-O(e)$ for small $e$ changes the log increment by $O(a e)+o(1)$.
* For the smooth symbols $Q,P$ the centered determinants are $D(Q),D(P)$ up to $o(1)$ uniformly at the shifted lengths. Here we use the continuous Borodin–Okounkov identity in I §4. The remainder is $\log\det(I-K)$, $0\le K$, with trace $\int_t^\infty (y-t)|(e^{i\beta})^\vee(y)|^2dy$ for the Hilbert-transform phase of the smooth log (inverse transform normalization $1/(2\pi)$). As in I §5, $\|\beta'\|_\infty,\|\beta''\|_1\le C a/\epsilon$, and also $\|\beta''\|_\infty,\|\beta'''\|_1\le C a/\epsilon^2$. Indeed partition by distance to each end on doubling scales $l\ge\epsilon$, with a fixed interior piece. Each rescaled smooth piece has derivatives through order four and size bounded by $Ca$, including the new taper by construction. The Hilbert transform of each differentiated piece is uniformly bounded by subtraction at the pole and integrable by the zero integral and quadratic decay. Scaling and summing give these bounds with constants independent of large fixed $C_0$. Choose $C_0$ so $|\beta'|\le t/2$. Two integrations by parts using the phase $\beta(u)-yu$ give
$$
 |(e^{i\beta})^\vee(y)|
 \le C\left(\frac{\|\beta'''\|_1}{y^3}
       +\frac{\|\beta''\|_\infty\|\beta''\|_1}{y^4}\right),\quad y\ge t .
$$
The constant at infinity can be subtracted, equivalently use the first integration on a growing cutoff and pass to the limit. The trace is $O(a^{-2})$, hence so is the log error.
* Consider the log determinant increment from $e^{f_*}$ to $e^Q$, and the two successive increments smoothing $e^G$ to $e^P$ at zero and then at one. Reflect the second about $1/2$. For either comparison call the denominators $A_f,A_g$ and increments $V_f,V_g$. On $(0,2\epsilon)$, $V_f=(1+O(\epsilon^2))V_g$. The positive log depths differ by $O(u^2)$ there, and the log derivative of $e^{-b'\Theta}(1-e^{-b'(1-\Theta)})$ in depth $b'>0$ is bounded in magnitude by $1+1/b'$ where nonzero. Use
$$
 M(u)=\operatorname{sinc}^{p}(u/(Rr)),\qquad
 p=\lceil C_2\log R\rceil,\qquad \eta=2p/(Rr)
$$
with $\operatorname{sinc} x=\sin(x)/x$. Multiplication embeds $\mathcal P_t$ injectively into $\mathcal P_{t+\eta}$ by Fourier support. On the increment $|M|^2\ge1-O(p/R^2)$. In both directions $|M|^2 A_i\le(1+O((Rr)^2)) A_j$. Indeed for $u<0$ both weights are one and up to $Rr$ the depths on the right differ by $O((Rr)^2)$. For $Rr\le u\le1/2$ the larger ratio is at most $C(u/r)^4$ by the taper bounds. Use $|\operatorname{sinc} x|\le\min(b_0,1/x)$ for $x\ge1$ with $b_0<1$ and choose $C_2$ large. Beyond $1/2$ a fixed power of $T$ suffices for the ratio and $(2Rr)^{2p}$ absorbs it.
* By min-max on the quotients $\int V_i|v|^2/\int A_i|v|^2$ the $f$ log increment at $T$ lies between the corresponding $g$ increments at $T\pm\eta$ up to $O(a(p/R^2+(Rr)^2))+o(1)=o(1)$. Sum the two comparisons, so the step increments telescope. The bulk increments agree after the factor two to $O(T\epsilon^3+\eta\epsilon a)=o(1)$. The smooth estimates and (12) at the two lengths give (13).

In particular the growing window, the inner floor and both bandwidth changes have been accounted for before extracting a constant.

## 6. Energy cancellations through constant order

Set $V(x)=\Theta(rx)H(x)$ so the cutoff in this variable is fixed. Then $D(h)-D(V)$ has a finite limit: $h-V$ is a fixed smooth compactly supported function away from zero and the mixed form converges by local stabilization and the integrable tail $C(1+\log x)/x^2$. We prove
$$
 D(Q)-\tfrac12 D(P)+D(h)
 \doteq \frac4{\pi^2}\left[\frac{a^3}{3}-a^2\log(1/r)
       +2a\int_1^\infty \chi_R(x)\frac{\log x}{x}\,dx\right]
       +\frac43\log(1/r). \tag{14}
$$

**Cross-boundary pairs.** For a function supported in $(0,l)$ the crossing part of $D$ is
$\int_0^l f_1(u)^2(1/u+1/(l-u))du/(4\pi^2)$.
Use $(0,2),(0,1),(0,\infty)$ respectively for $Q,P,V$. The $1/(2-u)$ term for $Q$ converges by domination, and the two ends for $P$ are equal. In its $1/u$ integral the far end may be replaced by the plateau with error $O(a^2 R^2r)=o(1)$. For $Q$ the piece $u>1$ converges and replacing $f$ on $0<u<1$ by $-4\log(4/u)$ makes a converging difference, by the $O(u^2)$ error. At the near end the squared heights in $Q$ and $P$ agree after this replacement up to $Rr$. On writing $x=u/r$ one may therefore start the difference at $r$ and remove the smooth cutoff. The square of $V$ restores the taper square removed with $P$, up to a fixed integral on $1\le x\le 2C_0$. The remaining expression is the bracket in (14) times $4/\pi^2$, since $\log(4/r)=a$.

**Interior pairs.** Suppress the common factor $1/(8\pi^2)$ temporarily. On $(0,2)$ subtract the constant $-4a$ from $Q$ leaving
$$
 4a(1-\Theta(u))+U(u),\qquad U(u)=\Theta(u)(f_*(u)+4a).
$$
On $(0,1)$ subtraction from $P$ leaves the two disjoint copies of $4a(1-\Theta(u))+V(u/r)$. For each copy extend its interior energy to the positive half-line: the errors and the interaction between the copies are $O(a^2 R^2r)=o(1)$ by separation. The half factor now leaves one copy. Thus the pure cutoff squares cancel to $o(1)$ and the square of $V$ cancels exactly after scaling. In the cross term with $1-\Theta$ compare $U(u)$ and $V(u/r)$. Below $Rr$ they differ by $O(u^2)$ with derivative $O(u)$. Above $Rr$ the difference is bounded by $C(1+\log(u/r))$ on $(Rr,2)$. With one coordinate below $2\epsilon$, use both derivative bounds when the other is below $4\epsilon$ and $C/v^2$ for the kernel otherwise. Including the factor $a$, the error is
$O(a(\epsilon^2+\epsilon+(1+\log R)/R))=o(1)$,
including the harmless extension tail. This leaves the interior energy of $U$ alone.

For precision write $U$ as the sum of $4\log(\max(u,r)/r)$, a fixed rescaled compact correction $B(u/r)$, the function $J(u)=4\log(4/(2+\sqrt{4-u^2}))$, and the cutoff errors at the two ends. Here $B(x)=4[\Theta(rx)\log x-\log\max(x,1)]$ for $x>0$. The lower error $(\Theta-1)J$ has interior energy $O(\epsilon^4)$ by scaling. The upper error $(\Theta(2-u)-1)f(u)$ has energy $O(\epsilon)$: after division by $\sqrt\epsilon$ and rescaling distance to 2 by $\epsilon$, it is supported in $[0,2]$ with differences bounded by $C|\sqrt x-\sqrt y|$ there and a smooth cutoff at the outer end. These errors give $o(1)$ even paired against the $O(a)$ energy of the full logarithm by Cauchy–Schwarz. The square of $B$ and its pairing with the model logarithm converge by scaling and the same integrable tail as for $h-V$. Its pairing with $J$ tends to zero by Cauchy–Schwarz restricted to pairs with one point in a shrinking interval, since $J$ has finite energy. Pairing $J$ with the model logarithm converges by domination: for $0<u<v<2$ use the differences $C\log(v/u)$ and $C(\sqrt{2-u}-\sqrt{2-v})$. Their product divided by $(v-u)^2$ is integrable, by splitting at $v=1$ and at $u=v/2$.

For the model logarithm the pairs straddling $r$ give a convergent integral by scaling (the tail involves $\log^2 x/(x-1)^2$). The rest gives
$$
 32\int_r^2\frac{du}{u}\int_1^{2/u}\frac{\log^2 x}{(x-1)^2}\,dx
 \doteq\frac{32\pi^2}{3}\log(1/r).
$$
The full inner integral equals $\pi^2/3$ by expansion or integration by parts. The omitted tail is $O(u(1+|\log u|^2))$ near zero. This proves (14), including convergence of its constant.

## 7. Assembly

Combine the tilt integral in (12) with the last term of the bracket in (14). Together they are
$$
 \frac{2a}{\pi} I+o(1),\qquad
 I=\int_0^\infty\log x\left[
 \sqrt{(1-\alpha/x)_+}-1+\frac{\alpha}{2x}{\bf1}_{x\ge1}
 \right]dx ,
$$
since removing the common taper costs $O(a(1+\log R)/R)$. As in II §7,
$$
 I=\frac{\alpha}{4}\left[(\log(2/\pi)-1)^2+1-\frac{\pi^2}3\right].
$$
For example replace $\log x$ by $x^s$ and differentiate at zero. Integration by parts for $-1<s<0$ gives the transform
$\alpha[(\alpha^s\Gamma(1-s)\Gamma(1/2))/((1+s)\Gamma(1/2-s))-1]/(2s)$.
The integral and derivative at zero converge by the subtracted tail.

Now $\log(1/r)=a-\log4=\log T-\log a$. The pure step in (2) and the first two terms of (14) give
$4(a^3/3+ba^2)/\pi^2-(\log a)/6$ up to a converging constant. The interior $4\log(1/r)/3$ and $2a I/\pi$ give $4D_* a/\pi^2$ up to a constant. All the preceding comparisons are equalities up to converging real constants or vanishing errors, so exponentiating proves (1).

Finally with $L=\log T$, $l=\log L$, $d_0=\log4$ we have
$a=L-l+d_0+(l-d_0)/L+O(l^2/L^2)$ by substitution in $a+\log a=L+d_0$. The coefficient left after subtracting $B(L)$ in the question from the polynomial in (1) and dividing by $L$ is
$d_0^2+(2b-1)d_0+D_*=(1+\log(2\pi))^2+1$.
This recovers the earlier limit while (1) controls the multiplicative scale.
