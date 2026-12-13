# A single entropy for a nonlinear density with distinct contact speeds

## 1. Class

In perturbation coordinates take $u=(r,m_1,\ldots,m_n)$ near zero, $\rho=1+r$ bounded away from zero, $z_i=m_i/\rho$. For a smooth scalar $f$ with $f(0)=0$, $f''\ge c>0$, and pairwise distinct constants $\kappa_i\ne f'(0)$ use

$$
 {\cal F}=(f(r),(f(r)+\kappa_i)z_i)_{i=1}^n,\qquad
 {\cal H}=\eta(r)+\rho\sum_i z_i^2/2,\qquad
 {\cal Q}=q(r)+\sum_i(f(r)+\kappa_i)z_i^2/2 .
$$

Here $\eta''\ge c>0$, $q'=\eta'f'$. In smooth variables the equations for $r,z_i$ have diagonal speeds $f'(r)$ and $(f(r)+\kappa_i)/\rho$. Shrink the state region for strict separation. The first field is genuinely nonlinear and the others linearly degenerate. The entropy identity follows by the chain rule and the Hessian form is $\eta''\,dr^2+\sum_i(dm_i-z_i\,dr)^2/\rho$. Thus one total strictly convex entropy is available. We assume its residual only, along with the other [problem hypotheses](proof.md), with no separate entropy assumption on $r$.

We prove $E_*\le C\varepsilon^{1/10}\sqrt{1+|\log\varepsilon|}$. As in the scalar case we may start the exact solution at the approximate initial data, paying $O(\varepsilon)$ by small-BV semigroup stability. The variables below initially refer to the approximate flow.

## 2. Weak transport becomes a strong estimate

Use the time-interpolated primitive $W$ of $r$ from [the scalar proof, Section 2](fan.md) and set

$$
 Y(t,x)=x+W(t,x),\qquad P(t,x)=x+\int_{-\infty}^x r(t,s)\,ds .
$$

Both maps at each time are uniformly increasing and bi-Lipschitz with bounded displacement from the identity. The first is also Lipschitz in time. For all $t$, $\|P-Y\|_\infty+\|Y_x-\rho\|_1\le C\varepsilon$. On any fixed sufficiently large spatial interval $\|Y_t+f(r)\|_1\le C\varepsilon$ at almost every time. Use $X$ for the inverse of $Y$ in space.

For one index write $\kappa=\kappa_i$, $z=z_i$, $m=m_i$, and
$Z(t,y)=z(t,P(t,\cdot)^{-1}(y))$. Use a compact test $\theta(Y(t,x)-\kappa t)$ in the $m$ equation. The integrand inside the strip is

$$
 z\,\theta'(Y-\kappa t)
 \{\rho(Y_t+f(r))+(f(r)+\kappa)(Y_x-\rho)\}.
$$

It has integrated absolute value at most $C\varepsilon\|\theta'\|_\infty$ on the fixed support. At the endpoints change $Y$ to $P$ at the same order of cost and substitute $dy=\rho\,dx$. Therefore for every $t$

$$
 \left|\int (Z(t,y)-Z(0,y-\kappa t))\theta(y)\,dy\right|
 \le C\varepsilon\|\theta\|_{W^{1,\infty}}.                   \tag{11}
$$

The test can be shifted arbitrarily and cut off on a common bounded interval. Both functions on the left have uniformly bounded variation by monotone change of variable. Convolve their difference at scale $\ell$, losing $O(\ell)$ in $L^1$. Pair the convolution with any bounded sign test by transferring the kernel to that test at Lipschitz cost $C/\ell$. Taking $\ell=\sqrt\varepsilon$ gives an $L^1$ error at most $C\sqrt\varepsilon$.

Define $\widehat z(t,x)=Z(0,Y(t,x)-\kappa t)$. Then $\|z-\widehat z\|_1\le C\sqrt\varepsilon$ at every time. Indeed replacing $P$ with $Y$ costs $O(\varepsilon)$ since the difference of a BV function at two arguments within distance $d$ is bounded almost everywhere by its variation measure on a radius-$d$ interval. Integrate using the inverse Lipschitz bound on either map.

## 3. Removing the transported part of the entropy

For any strip and compact Lipschitz test $\phi$, the residual for the density $\rho z^2/2$ and flux $(f(r)+\kappa) z^2/2$ has absolute value at most $C\sqrt{\varepsilon}\|\phi\|_{W^{1,\infty}}$. To see this, replace $z$ by $\widehat z$ as above, then replace $\rho$ by $Y_x$, and $f(r)$ by $-Y_t$ in the flux. The costs are $C\sqrt\varepsilon$ and $C\varepsilon$ times the test norm. The approximated pair

$$
 (Y_x,\kappa-Y_t)\, Z(0,Y-\kappa t)^2/2
$$

has zero residual exactly. In the change of variable $y=Y(t,x)-\kappa t$ the integral involves the time derivative of $\phi(t,X(t,y+\kappa t))$, multiplied by $Z(0,y)^2/2$. The endpoints cancel. This chain rule holds for the bi-Lipschitz space-time map by almost everywhere differentiability and Fubini. The bounds on the fixed interval suffice because the transported profiles have uniformly bounded support.

Subtract the finitely many transported entropy residuals. The density equation now has the single scalar entropy bound (3) with $D=C\sqrt\varepsilon$, while its conservation and time hypotheses are unchanged. Thus (4) gives the asserted rate for $r$ relative to the scalar entropy solution $\bar r$.

## 4. The comparison trajectory

Set $\bar P=x+\int_{-\infty}^x\bar r(t,s)\,ds$. Its time derivative is $-f(\bar r)$. The exact fields are

$$
 \bar m_i=(1+\bar r)Z_i(0,\bar P-\kappa_i t).
$$

Indeed the same change of variables proves both the conservation equations and equality for the contact parts of the entropy. The scalar part gives the entropy inequality. The total variation stays small by monotonicity and BV product bounds, with the initial threshold decreased by a fixed factor. The trajectory is continuous in $L^1$ by scalar continuity and the BV argument above. Thus it is the small-BV trajectory by the Bressan–Guerra uniqueness theorem as stated in [Bressan, Theorem 7.1](https://arxiv.org/abs/2310.16707). Finally $\|P-\bar P\|_\infty\le\|r-\bar r\|_1$, so the same BV comparison and (11) bound the contact errors by $C(\sqrt\varepsilon+\|r-\bar r\|_1)$. This proves the estimate for the coupled system.
