# Smooth autonomous reduction at parabolic infinity

Denis Titov · [Physics Commons PC-1589](https://openrsi.foundation/openrsi-physics/commons/p/PC-001589/)

## 1. Claim and the extra structure of the physical Hamiltonian

**Yes.** For every fixed Jacobi constant and mass parameter in the question there is a real smooth phase-periodic family of changes taking the local equations to those of an autonomous Hamiltonian. The change is symplectic on each spatial slice on the physical side, preserves the phase clock, and extends smoothly across the boundary, fixing it pointwise. A single neighborhood works for the entire phase circle. Neither analyticity nor a global integral on excursions away from the orbit is claimed.

Use [Garrido, Martín and Paradela, Lemmas 2.1–2.2, equations (2.1)–(2.3), §3 and Remark 5](https://arxiv.org/pdf/2411.02761#page=9). They obtain a sectorial normal form with a time-dependent remainder to arbitrarily prescribed finite order. We use their reduction, then work on a real strip including points far outside any fixed cone about the radial axis.

Put $x=(q+p)/\sqrt 2$, $y=(p-q)/\sqrt 2$. The spatial form is $c^{-1}x^{-3}dx\wedge dy$ with $c=2^{3/2}$. We use $\iota_{X_F}\omega=dF$, so
$$
X_F=c x^3(F_y\partial_x-F_x\partial_y),\qquad \dot\phi=\nu\ne0 .
$$
Only a nonzero constant clock is needed. The relevant additional property is
$$
 K=\tfrac12(y^2-x^2)+x^4 B(x,y,\phi)                                      \tag{1}
$$
up to a constant, with $B$ smooth on a full strip near $(0,0)$ and periodic. Indeed, $1/r=x^2/2$ and each Newtonian term is its mass times $r^{-1}$ times a function analytic in $1/r$ near zero with value one at zero, uniformly in angle. In the Jacobi relation the angular momentum term is a square times $1/(2r^2)$. Solving for the bounded angular momentum branch is smooth by the implicit function theorem since its linear coefficient at $1/r=0$ is $-1$. Thus the difference from $y^2/2-1/r$ after removal of the constant is divisible by $x^4$. This verifies (1) with $y$ a parameter, a stronger input than a total-degree Taylor estimate at a single point.

## 2. Averaging along the whole line at infinity

Adjoin $I$ with form $d\phi\wedge dI$ and use $\mathcal H=\nu I+K$. Auxiliary Hamiltonians will be independent of $I$. Their flows keep $\phi$ fixed and preserve the spatial form for each $\phi$. The extended bracket acts smoothly even at $x=0$ as a Poisson bracket. We use $\{F,G\}=dF(X_G)$ throughout.

We construct **one** smooth generator $W=O(x^4)$ such that the pullback of $\mathcal H$ by its time-one flow is
$$
 \nu I+H_0(x,y)+R(x,y,\phi),
 \qquad H_0=\tfrac12(y^2-x^2)+x^4 B_0(x,y),                                  \tag{2}
$$
where every derivative of $R$ vanishes at $x=0$ for all small $y$.

Work first in powers of $x$, with smooth coefficients on a fixed smaller $y$-interval and the phase circle. A spatial bracket of orders $a,b\ge0$ has order at least $a+b+2$. In the pullback expansion the first bracket of $\nu I$ with $W$ is $-\nu W_\phi$. All further brackets are spatial. If $x^j w_j(y,\phi)$ is added to $W$ for $j\ge4$, the order-$j$ coefficient therefore changes by exactly $-\nu\partial_\phi w_j$ and all lower orders stay fixed. Choose the periodic primitive that leaves just the mean of that coefficient. Induct from $j=4$. These finite jet calculations apply to actual smooth generators by the flow Taylor formula with integral remainder. Every additional spatial bracket increases order and the flow has $x_{\rm out}=x+O(x^7)$, so the remainder can be made invisible to any given jet.

For completeness realize the series by summing $\chi(x/\epsilon_j)x^j w_j$ with a smooth compactly supported cutoff equal to one near zero. On a smaller closed strip choose $\epsilon_j\downarrow0$ so derivatives of order at most $j-1$ of term $j$ have supremum at most $2^{-j}$. This is possible by the positive remaining power of $\epsilon_j$. The smooth sum realizes the prescribed jets. Its local time-one flow exists uniformly after shrinking the strip, as the spatial vector field vanishes at $x=0$ and the $I$ translation is bounded. Take $H_0$ to be the phase average after this pullback. This proves (2) without assuming convergence of the formal series.

## 3. Exact transport of the flat term

Write $H_s=H_0+sR$ for $0\le s\le1$ and $D_s=\nu\partial_\phi+X_{H_s}$. We will solve
$$
                  D_s G_s=R                                                        \tag{3}
$$
with $G_s$ smooth in all variables including $s$, periodic and flat along $x=0$. Estimates below also hold in a slightly larger compact $s$ interval.

Extend $B_0$ and $R/x^4$ by a smooth spatial cutoff in $|x|,|y|\le 2r_0$, equal to one on the inner box of radius $r_0$, for small $r_0$. Keep the quadratic part. For estimates at large distance only, multiply the spatial vector field by a smooth positive factor equal to one on that box and rapidly decreasing outside a larger box, for instance with Gaussian tails. This gives a complete smooth flow $\Phi_s^t$ with bounded vector-field derivatives of each positive order. It agrees with $D_s$ near the orbit. Denote the cutoff right side by $\widehat R$. For $x>0$ the equations have the form
$$
 \dot x=c b x^3(y+O(x^4)),\qquad
 \dot y=c b x^4(1+O(x^2)),\qquad b>0.                                             \tag{4}
$$
In the first equation the error inside the parentheses is bounded by $C x^4/r_0$ on the cutoff box, hence by $8C r_0^2 x$. In the second, differentiating the cutoff in $x$ contributes at most $C x^3/r_0$ inside the parentheses, hence at most $2C x^2$. Outside that box the errors vanish. In what follows $r_0$ is fixed. In particular $y$ is strictly increasing. The sign of $x$ is preserved.

Choose $a=1/4$. In the strip $|v|=|y/x|\le a$,
$$
 \dot v=c b x^3 (1-v^2+O(r_0^2))\ \ge\ c b x^3/2,                                \tag{5}
$$
and $\dot x$ has the sign of $y$ outside this strip. Thus both lines $v=\pm a$ can only be crossed upwards. Split $\widehat R=R_-+R_+$ on $x>0$ by multiplying by a smooth function of $v$ equal to one for $v\le-a$ and zero for $v\ge a$, and its complement. All derivatives are flat along $x=0$ since the cutoff derivatives cost only powers of $1/x$. Set
$$
 G_s(z)=-\int_0^\infty R_-(\Phi_s^t z)\,dt+
         \int_{-\infty}^0 R_+(\Phi_s^t z)\,dt,\qquad z=(x,y,\phi).                 \tag{6}
$$
The first integral uses future time only on the incoming side and the turn. The second uses past time only on the outgoing side and the turn.

## 4. Uniform estimates through the parabolic passage

Consider forward time and a starting point sufficiently close to the orbit. It suffices to estimate segments ending at $v(t)\le a$, since otherwise the first integrand and all its derivatives vanish. By (5) the segment consists of at most an incoming part $v<-a$ and a turning part $|v|\le a$, in that order. On the first part $x$ decreases and $|y|$ decreases. On the second, $|d\log x/dv|\le C$ by (4)–(5). Consequently $x$ changes by at most a fixed factor there. By taking the initial box small enough the entire relevant segment stays inside the box where $b=1$ and there is no spatial cutoff. This uses no bound on its duration.

Write $X=x(t)$ and $x_0=x(0)$. The following estimates hold with constants independent of the initial point, phase, $s$ and duration:
$$
 X\le C x_0,\qquad X\le C(1+t)^{-1/3},\qquad
 \int_0^t(x^2|y|+x^3)\,du \le C(1+\log(1/X)).                                   \tag{7}
$$
On the incoming part $-\dot x\ge c_1 x^3 |y|\ge c_1a x^4$. Integrating the derivative of $x^{-3}$ bounds the duration by a constant times the inverse cube of the last incoming $x$. The integral there is bounded by a constant times the decrease of $\log x$. On the turn all $x$ values are comparable to $X$ and $\int x^3du$ is bounded by (5). This also bounds its duration by $C X^{-3}$. Combining the two parts proves (7), including segments missing either part.

Adjoin $\dot s=0$ to the system. In local lifted phase coordinates the norm of its Jacobian along the segment is at most $C(x^2|y|+x^3)$ by (1)–(4). In particular the large clock speed contributes zero derivative. The linear propagator between **any** two times on the segment has norm at most $C X^{-C}$ by (7) and Gronwall's inequality. Every fixed higher derivative of the flow with respect to the initial point and $s$ is bounded on the same segment by $C_m X^{-b_m}$ for some finite $b_m$. Indeed, variation of constants at order $m$ uses only this linear propagator, bounded higher vector-field derivatives, and products of lower derivatives. The time integration costs at most another $C X^{-3}$. This inductive bound uses the terminal $X$ for all intermediate times.

It follows by the chain rule and flatness that for every differentiation order $m$ and every $N\ge0$ the corresponding derivatives of the forward integrand satisfy
$$
 \left|\partial^{m}_{z,s}(R_-\circ\Phi_s^t)(z)\right|
 \le C_{m,N} X^{N+6}\le C'_{m,N}x_0^N(1+t)^{-2}.                                \tag{8}
$$
We can take as many spatial powers as needed before the chain rule. The backward estimate for $R_+$ follows by reversing time and replacing $y$ by $-y$, which gives the same inequalities with the opposite clock. Thus (6) is smooth on the physical side by differentiation under the integral, and all derivatives extend by zero through $x=0$, uniformly even as $|y|/x$ becomes unbounded. The zero extension is smooth by successive one-variable difference quotients across the line. Translating the integration limits along the flow gives (3) locally, with both signs positive. If desired one can also solve on $x<0$ by setting $X_*=-x$ and using $y$ unchanged, for which (4) has the same leading signs. Both solutions then glue by flatness.

## 5. The change of coordinates

Let $\Psi_s$ be the extended Hamiltonian flow in auxiliary time $s$ generated by $G_s$, starting at the identity. The spatial field is flat at the line, so for $0\le s\le1$ all trajectories starting sufficiently near the orbit remain in the region of (3), uniformly in phase. Direct differentiation gives
$$
 \frac{d}{ds}[(\nu I+H_s)\circ\Psi_s]
 = (R+\{\nu I+H_s,G_s\})\circ\Psi_s
 = (R-D_sG_s)\circ\Psi_s=0 .
$$
Consequently the composition of the averaging flow with $\Psi_1$ (the latter applied first) pulls the original extended Hamiltonian back to $\nu I+H_0$. Projecting away $I$ gives the desired phase-periodic conjugacy. Each spatial map and its inverse are smooth through the line and preserve the specified singular form wherever $x>0$. The new one-degree-of-freedom Hamiltonian is nonconstant by its quadratic part. The auxiliary extension of the flow used for the integral has no bearing on the physical clock in this identity.

The argument is local to infinity. It imposes no matching condition around a global return through the region of the primaries, where a homoclinic splitting may occur.
