# From the Coulomb potential to classification of ancient states

## Claim and structure

We propose an affirmative answer to [PC-669](https://openrsi.foundation/openrsi-physics/#commons/p/PC-669), the ancient-solution question of [Silvestre, Conjecture 7.5](https://arxiv.org/pdf/2204.06401#page=24). This is a written argument for independent review. The local Fisher estimate in [the companion proof](fisher.md) is essential.

Let $f$ be a smooth nonnegative classical solution on $(-\infty,0]\times\mathbb R^3$, bounded by one, of
$$
 \partial_t f=\nabla\cdot((K*f)\nabla f-f(b*f)),\qquad
 K(z)=\frac{I-\hat z\otimes\hat z}{8\pi |z|},\quad
 b=\operatorname{div}K=-\frac{z}{4\pi|z|^3}.
$$
Suppose $\int f(t,v)/\langle v\rangle\,dv<\infty$ at each time, where $\langle v\rangle=\sqrt{1+|v|^2}$. In particular this bound need not be uniform in time. The two first-order terms in the divergence form cancel because $\operatorname{div}K=b$, and $-\operatorname{div} b=\delta_0$ produces $+f^2$. Thus the operator is exactly [Silvestre (7.2)](https://arxiv.org/pdf/2204.06401#page=18), with no additional diffusion matrix.

**Theorem.** Then $f$ is zero or a stationary Maxwellian $a\exp(-c|v-u|^2)$ with $a,c>0$.

It is enough to exclude infinite mass at a nonzero slice. The [finite-mass proof](proof.md), Sections 1–7, treats the remaining case, starting with just one nonzero slice of finite mass. That argument is independent of this one. The intermediate proofs [growth.md](growth.md) and [power.md](power.md) explain earlier, more restricted growth tests and are not prerequisites here.

The key normalized statement is as follows. Allow any finite upper bound $F$ on the density. Use $d_v=\langle v\rangle$, $W(t)=\int f/d_v$ and $m_t(x,r)=\int_{B(x,r)} f$. For $L\ge 10$ suppose
$$
 W(0)\le L,\quad m_0(0,1/8)\ge L^{-1},\quad
 \int_{|v|\ge1} f(0,v)/d_v\,dv\ge L^{-1}. \tag{A}
$$
Then
$$
 m_0(0,r)\le C L^C r^2 \qquad (0<r\le1). \tag{B}
$$
No constant in (B) depends on $F$. Letters $C,c$ indicate positive numerical constants which may change between uses. $P$ denotes an upper bound $C L^C$ and may increase a fixed number of times. Lower bounds $1/P$ have the corresponding meaning. Exponents such as the small spatial power below are absolute. Thresholds may be enlarged by numerical constants throughout.

### How (B) excludes every infinite tail

Translate a nonzero slice to time zero. Suppose its mass is infinite. Define
$$
 U_j=\int \min(1,2^j/|v|) f(0,v)\,dv,\qquad
 M_j=m_0(0,2^j),\qquad a_j=M_j/U_j .
$$
Then $U_j\to\infty$ and $2^{-j}U_j\to0$, by monotone and dominated convergence respectively. We have
$$
 U_{j+1}\le(2-a_j)U_j,\qquad
 2^{-j}U_j-2^{-j-1}U_{j+1}\le 2^{-j-1}M_{j+1}.
$$
The first implies $\sum(1-a_j)=\infty$. The second, by division by $2^{-j-1}U_{j+1}$ and the vanishing of $2^{-j}U_j$, gives $\sum a_j=\infty$. Also $a_{j+1}\ge a_j/2$. Consequently along arbitrarily large $j$ both $a_{j-3}\ge j^{-2}$ and $1-a_j\ge j^{-2}$. Otherwise for every sufficiently large $k$ with $a_k\ge k^{-2}$ we have $a_{k+3}>1-(k+3)^{-2}$. This gives the same premise for the following three indices $k+3,k+4,k+5$ by the factor-two bound, and induction forces a summable tail for $1-a_j$.

Set $R=2^j$, $M=U_j$. For any $R,M>0$ and centre $x$, the rescaling
$$
 \widetilde f(s,v)=\frac{R^3}{M} f(t_*+(R^3/M)s,x+Rv) \tag{C}
$$
solves the same equation, by the homogeneities of $K,b$. Its total density bound is finite for each choice. Use $x=0$ at this slice. The normalized weighted mass is at most one, the central mass at least $a_{j-3}/8$, and the exterior weighted mass at least $(1-a_j)/\sqrt2$. Thus (A) holds with $L=16j^2$. For any fixed ball about zero of positive mass and radius $s$, (B) implies
$$
 m_0(0,s)\le C j^{C} U_j(s/R)^2\le C_s j^C W(0)/R
$$
in original variables, since $U_j\le\sqrt2 R W(0)$. This is impossible. It remains to prove (B).

## 1. Two separated populations and a controlled interval

Work in the normalization (A). On a compact subinterval of a nonzero time component $W$ is bounded, by Section 2 of [the finite-mass proof](proof.md). Its argument works with any fixed $F$. The matrix $K*f$ is uniformly positive on compact subcylinders of that component. A ball with a positive lower density supplies this locally in time and a finite cover suffices. The scalar equation $f_t=(K*f):D^2 f+f^2$ and the strong parabolic minimum principle then give $f>0$ on the component, including a nonzero right endpoint. One can apply the principle on bounded cylinders joining a positive neighbourhood at an earlier time to the point in question.

Take a smooth $0\le\psi\le1$ equal to one on $B_{1/8}$ and supported in $B_{1/4}$, the square of a smooth cutoff. In the exterior take a fixed smooth conical cutoff $\omega$ supported in $\{|w|\ge3/4,\ n\cdot w\ge(4/5)|w|\}$ for some unit $n$. Use a finite cover, with uniformly bounded derivatives of order $j$ by $C d_w^{-j}$ for $j=0,1,2$, so that $0\le\omega\le1$ and $\int \omega f(0)/d_w\ge c/L$ for the chosen member. The three bounds
$$
 W(t)\le 2L,\qquad \int\psi f\ge1/(2L),\qquad
 \int \omega f/d_v\ge c/(2L) \tag{1}
$$
hold initially on some interval ending at zero. Indeed $\int u f$ is continuous there for any of the three tests. To see this for the decaying tests use the symmetric weak formula in Section 2 of the finite-mass proof with compact cutoffs at radius $N$. For $|v|\le 2d$, $d\ge1$, the potential $\int f(w)/|v-w|\,dw$ is at most $C(F^{1/3}(d W)^{2/3}+W)$, by splitting inside and outside $B_{4d}$. The Hessian and the gradient difference divided by $|v-w|$ cost $C(d_v^{-3}+d_w^{-3})$. This uses the mean value estimate up to half the smaller radius and the individual first derivatives elsewhere. The resulting dyadic series is summable uniformly in $N$ on compact intervals, justifying the integrated formula. Constants in this preliminary justification may depend on $F$.

We next prove (1) on an interval of length $1/P$ and a quantitative entropy bound there **independent** of $F$.
## 2. Weighting the logarithmic gradients

Assume (1). Write $f_*=f(w)$, $z=v-w$, $e=\nabla\log f$, $\chi=d_v^{-3/2}$ and $H=f(1-\log f)$. Write $|u|_K^2=u\cdot K(z)u$. Define
$$
 D_\sigma=\tfrac12\iint ff_*|\sigma(v)e(v)-\sigma(w)e(w)|_K^2,\quad D=D_\chi,\qquad
 G=\iint \frac{ff_*(1+|\log f(v)|)^2}{d_v^5|z|}.
$$
All velocity pair integrals use $dv\,dw$. The powers $3/2$ and $5$ are important. The potential bounds alone permit linear growth of mass in balls.

For any smooth compact $\sigma$ with $|\nabla^j\sigma|\le C d_v^{-3/2-j}$ for $j=0,1,2$,
$$
 \left|\frac d{dt}\int\sigma^2 H-D_\sigma\right|
 \le \tfrac12 D_\sigma+C G. \tag{2}
$$
Indeed using $\operatorname{div} b=-\delta_0$ gives
$$
 (\textstyle\int\sigma^2 H)'=
 \int\sigma^2(f|e|_{K*f}^2-f^2)
 +\int H\{(K*f):D^2(\sigma^2)+2(b*f)\cdot\nabla(\sigma^2)\}.
$$
In the cross term of $D_\sigma$ integrate twice by parts. Besides $\int\sigma^2 f^2$ the terms have $\nabla\sigma(v)\otimes\nabla\sigma(w)$ against $K$ or $\sigma(w)\nabla\sigma(v)-\sigma(v)\nabla\sigma(w)$ against $b$. The last vector is bounded by $C|z|(d_v^{-5}+d_w^{-5})$ by the mean value estimate when $|z|\le\min(d_v,d_w)/2$ and direct bounds otherwise. Hence the cross and Hessian errors cost $CG$.

For the drift integrate $2b=(\operatorname{div}_v-\operatorname{div}_w)K$ by parts. Besides a Hessian term we obtain
$$
 -\iint H(v)f_*\,\nabla(\sigma^2)(v)\cdot K(z)(e-e_*)
 +\iint f_*\,\nabla(\sigma^2)(v)\cdot K(z)\nabla f(v).
$$
The second integrates once more in $v$ and the resulting drift with $ff_*$ symmetrizes, costing $CG$. For the first use
$$
 \sigma(v)(e-e_*)=\sigma(v)e-\sigma(w)e_*+(\sigma(w)-\sigma(v))e_* .
$$
The first difference costs at most $D_\sigma/2+CG$. In the last piece integrate $f_*e_*=\nabla f_*$ by parts in $w$ before taking absolute values. The cost is bounded by
$$
 C\iint\frac{|H(v)|f_*}{|z|}|\nabla\sigma(v)|
 \bigg(|\nabla\sigma(w)|+\frac{|\sigma(w)-\sigma(v)|}{|z|}\bigg).
$$
The parentheses are at most $C(d_v^{-5/2}+d_w^{-5/2})$. Young's inequality puts the log factor on the $v$ weight, giving $CG$. Exterior integrations can first be made with an extra cutoff far beyond the compact support. Its derivatives cost an additional inverse radius against $K$, so disappear by weighted integrability. The identities use distributional derivatives of $K$ including the delta mass.

Formula (2) holds also for $\chi$ in integrated form. For this passage only we may use the actual finite $F$. On $B_{2d}$ the bound for the potential from Section 1 and the estimate
$\int_{B_{2d}}f(1+|\log f|)^2\le C_{F,L}d(1+\log d)^2$
(by splitting at $(2d)^{-10}$) make $G$ integrable on compact time intervals and give uniformly summable tails for $\int\chi^2 H$. Apply (2) to $\chi$ times smooth cutoffs at increasing radii. The squares have uniformly bounded spacetime integral. So do their diagonal terms since the cross term is bounded by $\int\chi^2 f^2+CG$. Fatou gives integrability of the full weighted diagonal, which now dominates the squares for passage to the limit. Thus $H_\chi=\int\chi^2H$ is absolutely continuous, with (2) almost everywhere.

There is an independent variation bound for any smooth test $u$ with $|\nabla^j u|\le C d_v^{-1-j}$ for $j=0,1,2$,
$$
 \left|(\textstyle\int u f)'\right|\le P(1+\sqrt D). \tag{3}
$$
Use the weak integrand $-ff_* (\nabla u(v)-\nabla u(w))\cdot K(z)(e-e_*)/2$. Split the last vector as
$$
 \frac{2(\chi(v)e-\chi(w)e_*)}{\chi(v)+\chi(w)}
 +\frac{\chi(w)-\chi(v)}{\chi(v)+\chi(w)}(e+e_*).
$$
Write $a=\min(d_v,d_w)$, $b'=\max(d_v,d_w)$. The squared test factor in the first term is at most $C a^3|z|/a^6\le C/(ab')$ when $|z|\le a/2$. Otherwise $|z|\ge c b'$ and it is at most $C a^3/(a^4 b')$. This gives $C W\sqrt D$. In the second term integrate by parts in the simultaneous translation direction, which leaves $K$ unchanged. The ratio is bounded by $C\min(1,|z|/a)$ and its derivatives by $C/a$. The differentiated product of the ratio and the gradient difference divided by $|z|$ is bounded by $C/(a^3 b')$ in both cases. This gives $C W^2$. The calculation is first made with $u$ compact and a cutoff on the other variable far beyond that support. Its derivative terms have the same integrable majorant. Then approximate the decaying $u$ by compact tests with the same bounds. In this argument the unweighted log-gradient pairing is understood through the cutoff limit. One need not integrate $|e_*|$ in the far field. For compact $u$ the cutoff error before the split can be checked by moving the two score derivatives onto the kernel and the tests. On a remote shell of radius $N$ the extra derivative of the cutoff costs $C N^{-2}$ including the kernel, multiplied by the mass there and the fixed local mass. This tends to zero by (1).
## 3. The transverse estimate works even when the outer group escapes to infinity

At a time with $D<\infty$ put $A=1+\sqrt D$. For a weight $\lambda$ let $m_\lambda=\int\lambda f$, $Y_\lambda=\int w\lambda f$. For $\lambda=\psi$ and $\lambda=\omega/d_w^2$,
$$
 \int_{B_{2d}}|(m_\lambda v-Y_\lambda)\times\chi(v)\nabla f(v)|\,dv
 \le P d^2 A,\qquad d\ge1 . \tag{4}
$$
To prove it integrate $ff_*(v-w)\times(\chi(v)e-\chi(w)e_*)\lambda(w)$ first in $w$. Cauchy–Schwarz bounds its $L^1_v$ norm by
$$
 C\sqrt D\, \left(\int_{B_{2d}}f(v)\int f_* |v-w|^3\lambda(w)^2\,dw\,dv\right)^{1/2}
 \le P d^2\sqrt D.
$$
Here $|v-w|^3\lambda^2\le C d^3/d_w$ on this set. The term involving $\nabla f_*$ integrates onto $\lambda\chi$ since rotation fields are divergence free. It costs at most $P d^2$ by $|v-w||\nabla(\lambda\chi)|\le C d/d_w$ and $m_t(0,2d)\le P d$. The same estimates justify removal of a distant cutoff.

Put $y=Y_\psi/m_\psi$ and $b_0=Y_{\omega/d^2}-m_{\omega/d^2}y$, with $d$ in the weight denoting $d_w$. By the cone choice $n\cdot b_0\ge c/L$ since $n\cdot(w-y)\ge c d_w$ there. **No division by the outer weight mass is needed.** Subtract $m_{\omega/d^2}/m_\psi$ times the first rotation field from the second. For $\Pi$ the projection perpendicular to $b_0$ we get
$$
 \int_{B_{2d}}|\Pi\nabla f|\le P d^{7/2} A . \tag{5}
$$
Multiplying by a cutoff supported in $B_{2d}$ and integrating against the divergence of the transverse unit radial vector about any $w$ gives
$$
 \sup_w\int_{B_d}f(v)/|v-w|\,dv\le P d^{7/2} A .
$$
Indeed in the transverse plane the divergence equals the reciprocal transverse distance with no point mass. This dominates the three-dimensional reciprocal. The cutoff derivative costs $P$. For evaluation at $v\in B_d$ add the exterior beyond $4d$ using $W$. Thus the complete potential on $B_d$ has this same upper bound.

For logarithms we also need a third centre. Choose a unit $\nu\perp b_0$. By (5) on a fixed ball and integration along lines the $\psi f$ mass in $|\nu\cdot(v-y)|<s$ is at most $P s A$. Taking $s=1/(P A)$ with the polynomial sufficiently large leaves at least half of $m_\psi$ outside. The weight $\psi(1+\nu\cdot(w-y))$ is nonnegative, has the same mass and bounded derivatives, and its barycentre is displaced from the line through $y$ in direction $b_0$ by at least $1/(P A^2)$ by the variance bound. Applying (4) again and resolving the two nonparallel cross products gives
$$
 \int_{B_{2d}}|\nabla f|\le P d^{7/2}A^3,\qquad
 \|f\|_{L^{3/2}(B_d)}\le P d^{7/2}A^3
$$
by the cutoff Sobolev inequality. Consequently, for $j=1,2$,
$$
 \int_{B_d}f(1+|\log f|)^j
 \le C L d(1+\log L+\log d+\log A)^j. \tag{6}
$$
Split at $(2d)^{-10}$ and $(2LdA)^{C_1}$. With a sufficiently large numerical $C_1$, the integral above the upper threshold is at most one, by the $3/2$ bound and $s(1+\log s)^2\le C s^{3/2}(2LdA)^{-C_1/4}$ there. Increasing $C_1$ makes this contribution at most $L^{-2}$ on fixed balls. In particular
$$
 \int\psi f\log^+ f\le L^{-2}+C(\textstyle\int\psi f)(1+\log L+\log A). \tag{7}
$$
Summing (6) times the potential bound in $G$ costs dyadic powers $d^{-5+1+7/2}=d^{-1/2}$ with log factors. Summation in $H_\chi$ costs $d^{-2}$. Its upper bound uses $s(1-\log s)\le s\,10\log(2d)+(2d)^{-10}$ on each annulus. We conclude
$$
 G\le P(1+D)^{3/4},\qquad
 -C L(1+\log L+\log(1+D))\le H_\chi\le C L. \tag{8}
$$
Here $A(1+\log A)^2\le C(1+D)^{3/4}$.

## 4. Uniform time, entropy per central mass, and local Fisher in time

By (2) and (8),
$$
 H_\chi'\ge D/4-P,\qquad D/4\ge L^{-C}\exp(-H_\chi/(C L))-1 .
$$
On any interval $[a,a+l]$ in (1) with $l\le L^{-C_2}$ take $C_2$ large enough that $(1+P)l\le1$. Multiplying by $\exp(H_\chi/(C L))/(C L)$ and using the scalar integrating factor gives
$$
 \exp(H_\chi(a+s)/(C L))\ge L^{-C}s \quad(0<s\le l),\qquad
 \int_{a+l/2}^{a+l}D\le C L(1+\log L+|\log l|).
$$
For the latter use the midpoint lower and terminal upper bounds. Applying the same argument to successive first halves and summing (3) gives
$$
 \operatorname{osc}_{[a,a+l]}\int u f\le P\sqrt l(1+|\log l|)^{1/2}. \tag{9}
$$
Take $l=L^{-C_3}$ for a sufficiently large fixed exponent. The bound on any interval of length up to $l$ is below $\min(1,c)/(10L)$. Thus (1) holds on $[-l,0]$ by continuity. A zero endpoint is excluded by the central compact test, and at a nonzero endpoint Section 1 applies.

On the last half of this interval $\int G\le P l^{1/4}(1+|\log l|)^{3/4}$ by (8), which can be made at most $L^{-2}$ by increasing $C_3$. Select $s$ in $[-l/2,-l/4]$ with $D(s)\le P$. We need the following refinement of (7) at later times, with $M(t)=\int\psi f(t)$:
$$
 \int\psi f(t)\log^+ f(t)\le C M(t)(1+\log L)
 \qquad(-l/4\le t\le0). \tag{10}
$$
Indeed (7) and (9) give the corresponding lower bound for $\int\psi H(s)$, as $M(s)\le 2M(t)$. Apply (2) to $\sqrt\psi$ and use the small integral of $G$. The positive entropy from $f\le1$ is at most $C M(t)(1+\log L)$, by splitting at $L^{-4}$. This proves (10).

Thus **every** slab of half-width $\eta=1/P$ contains at most half of the $\psi f$ mass. To see this discard $f>L^{C_4}$ at cost at most $M(t)/4$ by (10) and take $\eta$ small enough that the bounded part in the slab has mass at most $M(t)/4$ by volume. In particular the covariance of the probability $\psi f/M(t)$ has smallest eigenvalue at least $\eta^2/2$.

We will use on $I=[-l/4,0]$
$$
 \int_I \mathcal I(t)\,dt\le P,\qquad
 \mathcal I(t)=\int_{B_5} f |\nabla\log f|^2. \tag{11}
$$
For detail, apply the proof of (4) **before** integrating in $v$ to the weights $\psi$ and $\psi(1+e_j\cdot(w-y))$, $j=1,2,3$, for the coordinate vectors $e_j$. On $B_5$ the result, squared and integrated against $f(v)$, bounds
$\int_{B_5} f|(v-y_\lambda)\times \chi e|^2\le P(1+D)$
for each normalized barycentre $y_\lambda$. This follows by Cauchy–Schwarz in $w$ with the bounded factor $\int f_*|z|^3\lambda^2$ there, and the integrated derivative on $\lambda\chi$ is bounded by $P$ at each $v$. The three barycentre displacements are the columns of the covariance matrix. For any vector $u$ the sum of their squared cross products with $u$ is at least twice the square of the smallest eigenvalue times $|u|^2$, by diagonalization. Subtraction and integration prove (11). We now obtain a different estimate valid on the same interval.
## 5. From (10) to a power bound in all small balls

We first isolate a consequence of (10). If a rescaled ancient solution satisfies (A) with parameter $L'$, and its mass on a ball about zero of radius $2^{-h}$ is one, with $h\ge4$ and mass on the unit ball at most two, then
$$
 h\le C(1+\log L'). \tag{12}
$$
Indeed by Jensen the inner ball alone contributes at least $3h\log 2-\log |B_1|$ to the integral of $f\log^+ f$ there. Use (10) with $M(0)\le2$. Up to this point neither (B) nor any estimate in the Fisher supplement has been used.

**Claim.** There exists an absolute $\alpha>0$ such that on $I$,
$$
 m_t(x,r)\le P r^\alpha\qquad (|x|\le4,\ 0<r\le1). \tag{13}
$$
The proof needs both an upper envelope extending to larger scales and a source of mass away from $x$. For all $|x|\le4$,
$$
 \int f(t,v)/\langle v-x\rangle\,dv\le C L,\qquad
 \int_{|v-x|\ge c_*} f(t,v)/\langle v-x\rangle\,dv\ge c/L
$$
with $c_*=1/8$. For the second bound use the central population if $|x|\ge1/2$ and the exterior cone otherwise.

Fix $t,x$, abbreviate $m(r)=m_t(x,r)$, and choose a small absolute $0<\alpha<1/2$ below. The maximum $A_0$ of $m(s)/s^\alpha$ over $0<s\le1$ is attained since the actual height is finite. If $A_0\le L$ there is nothing to prove. Otherwise take a maximizing $s$, put $M=m(s)=A_0s^\alpha$, and for $s\le d\le1$ use
$$
 U(d):=\int f(t,v)\min(1,d/|v-x|)\,dv
 \le C A_0 d^\alpha= C M(d/s)^\alpha . \tag{14}
$$
For radii up to one this follows by annular summation with $\alpha<1/2$ and beyond one by $C L d$. Constants are uniform in $\alpha$.

We show that the mass stays below $2M$ at all doubled radii $2^h s\le1$. At every integer $h\ge4$ before the first doubling, write $d=2^h s$ and
$$
 a_h=\frac{m(2d)-m(d)}{M}.
$$
If positive, use (C) with centre $x$, radius $d$, mass $M$ at this time. The rescaled unit ball has mass below two, the ball of radius $2^{-h}$ has mass one, the total weighted mass is at most $C2^{\alpha h}$, and the exterior weighted mass is at least $a_h/\sqrt5$. Thus (12) gives
$$
 \min(1,a_h)\le C'\exp[-(1/C-\alpha\log 2)h].
$$
Choose $\alpha\log 2\le1/(2C)$ and then an absolute $h_0\ge4$ with the sum of $C'e^{-h/(2C)}$ over $h\ge h_0$ below $1/4$. Reduce $\alpha$ so $2^{\alpha h_0}<3/2$. Through $h_0$ the envelope gives the ratio below $3/2$ wherever these scales occur. Later the bounds on $\min(1,a_h)$ control $a_h$ itself since each is below one. They sum to less than $1/4$, including the increment that would first cause doubling. This proves the assertion.

If $s\ge c_*/16$, $A_0\le C L$ directly. Otherwise take the largest $h$ with $d=2^h s\le c_*$. Then $h\ge4$, $d>c_*/2$ and the exterior weighted mass of the rescaled state is at least $c/(L M)\ge c'/L^2$. Apply (12) once more with parameter $C L^2 2^{\alpha h}$, using (14) and the no-doubling bound. It gives $h\le C(1+\log L+\alpha h\log2)$. The same numerical choice of small $\alpha$ absorbs the last term, giving $s\ge 1/P$ and $A_0\le P$. This proves (13). Each invocation of (12) has its own past interval in the rescaled variables. This is where availability of arbitrarily long past time is crucial.

## 6. Closing the estimate

On $I$ we have a weighted mass bound, mass away from every thin tube by (10), integrated local Fisher information (11), and the positive exponent (13). Apply the [local Fisher lemma](fisher.md), with $B$ in that lemma a fixed polynomial in $L$. Its conclusion is
$$
 \int_{B_1} f(0,v)|\nabla\log f(0,v)|^2\,dv\le P.
$$
The three-dimensional Hardy inequality applied to $\sqrt{f(0)}$ times a cutoff equal to one on $B_{1/2}$ and supported in $B_1$ now gives
$\int_{B_{1/2}} f(0,v)/|v|^2\,dv\le P$.
For clarity, the Hardy constant four follows by integrating $\operatorname{div}(v/|v|^2)=1/|v|^2$ and applying Cauchy–Schwarz. This proves (B) for small radii, and the others follow from (A). The argument preceding Section 1 now excludes infinite mass. Applying the [one-slice theorem](proof.md) finishes the claim.
