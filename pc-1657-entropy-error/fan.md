# Backward comparison with a single entropy

## 1. Scalar statement

On any fixed compact time interval take the assumptions of [Section 1](proof.md) for scalar $v$, with $f''$ and $\eta''$ bounded above and below by positive constants on a state neighborhood. Allow even the weaker entropy hypothesis

$$
 R_{\eta,q}(s,t;\psi)\ge -D\|\psi\|_{W^{1,\infty}},\qquad
 \psi\ge0,\qquad \varepsilon\le D\ll1.                          \tag{3}
$$

The conservation and time conditions remain as in the problem. Then

$$
 E_*\le C D^{1/5}\sqrt{1+|\log D|}.                            \tag{4}
$$

Use $D=(1+T)\varepsilon$ in the scalar problem. We can replace $u_0$ by $v(0)$ using contraction and the initial error. Subtract a constant from $f$ so $f(0)=0$. Use smooth uniformly convex extensions if necessary. Work on a slightly larger closed interval $[-K,K]$ than the state range, with $K>0$, where both convexity bounds hold. All constants below can depend on the fixed problem parameters but not on the tolerance.

The proof uses the primitive, a backward fan with bounded slopes, and a weighted terminal relative entropy estimate. In particular it needs neither the total positive entropy production nor an assumed shock decomposition. The connection to earlier potential methods is discussed in [sources](sources.md).

## 2. A Lipschitz approximate primitive

Assume $T>0$ and $\varepsilon$ small. Partition time into equal intervals with length between $\varepsilon$ and $2\varepsilon$. At the nodes set $W(t,x)=\int_{-\infty}^x v(t,y)\,dy$ and interpolate linearly in time. The time modulus and bounded values make $W$ uniformly Lipschitz. On each fixed bounded spatial interval $I$ containing the support in its interior,

$$
 \|W_x(t)-v(t)\|_1\le C\varepsilon\quad\text{at every time},
 \qquad
 \|W_t(t)+f(v(t))\|_{L^1(I)}\le C_I\varepsilon\quad\text{a.e.}    \tag{5}
$$

Indeed the first estimate is direct. Against any smooth $g$ supported in $I$, $|g|\le1$, use the test $\int_y^\infty g(x)\,dx$ in the conservation law on a grid strip. Cut off outside a larger interval and extend constantly in time on the strip, with a fixed time cutoff. Its test norm is bounded by $C_I$. Fubini and division by the step give the second estimate with the strip average of $f(v)$ in place of its instantaneous value. The replacement costs $C\varepsilon$ by the time modulus and the flux Lipschitz bound. Duality gives (5). This avoids differentiating a residual of uncontrolled pointwise size.

The tests below can be Lipschitz. A spatially compact Lipschitz test on a closed time slab can be extended by its endpoint values and cut off in time, preserving positivity and bounding the norm by a fixed multiple. Convolution by a positive mollifier gives uniform convergence of the values and bounded, almost everywhere convergent first derivatives in the interior. This justifies both residual inequalities including endpoint terms.

## 3. Upper comparison

Let $H$ be the primitive of the entropy solution from $v(0)$. With $L=f^*$ the Legendre transform it is the Hopf–Lax infimum of $W(0,y)+t L((x-y)/t)$, see [the Lax–Oleinik representation](https://arxiv.org/abs/1302.1650). Minimizers have bounded velocity by the initial Lipschitz bound. On parallel translates of a minimizing segment with speed $b$, integrate $W_t+bW_x\le L(b)+|W_t+f(W_x)|$. Average over shifts of size $\sqrt\varepsilon$. The error integral is at most $C\varepsilon/\sqrt\varepsilon$ by (5) and Fubini. Both endpoints cost $C\sqrt\varepsilon$ by the Lipschitz bound. Thus $W-H\le C\sqrt\varepsilon$ on any fixed bounded spatial interval, uniformly in time. Only almost every shifted line is used.

## 4. A backward fan

Fix a target $(t_*,x_*)$, $0<t_*\le T$, with $x_*$ in a fixed interval containing both supports. For $0<h<1$ let $\tau=t_*-t+h$ and

$$
 B(t,x)=H(t_*+h,x_*)-
      \sup_{|p|\le K}\{(x_*-x)p-\tau f(p)\},
 \qquad
 \Phi=B-\int_0^t d(r)\,dr,\qquad d(t)=A h/\tau .
$$

The exact entropy solution is extended to $T+1$ for this formula only. The maximizing slope $k=B_x$ is the clipped inverse of $f'$ at $(x_*-x)/\tau$. In particular $B_t=-f(k)$, and almost everywhere

$$
 k_t+f'(k)k_x=0,\qquad -C/\tau\le k_x\le0,\qquad
 b_x\le0\quad\text{for } b=f'(k).
$$

These functions are Lipschitz for fixed $h$ and the identities hold also off the central fan, where $k$ is constant. We have $B(0,x)\le W(0,x)$ even with clipping. This follows from Hopf–Lax on the central interval. Outside it the affine tails decrease outward with slope magnitude $K$ greater than the initial Lipschitz constant. The time derivative of $H$ is bounded, so $B(t_*,x_*)$ differs from $H(t_*,x_*)$ by at most $Ch$.

Put $\psi=(\Phi-W)_+$. It starts at zero and has compact spatial support in a fixed interval independent of $h$ by the affine tails. Up to the first time $t_f\le t_*$ when $\sup_x\psi=h$, it is bounded by $h$, with uniformly bounded Lipschitz constant. Work provisionally up to this time. Every product $\eta'(k)\psi$ also has bounded Lipschitz norm independent of $h$, because $h/\tau\le1$. We will exclude this first hitting time.

## 5. Relative entropy and the cost of attaining height $h$

Write
$$
 E=\eta(v)-\eta(k)-\eta'(k)(v-k),\qquad
 Q=q(v)-q(k)-\eta'(k)(f(v)-f(k)),\qquad
 F=f(v)-f(k)-b(v-k).
$$

Both $E$ and $F$ are comparable to $|v-k|^2$. By (3), the conservation test $\eta'(k)\psi$, and integration by parts in the terms containing $k$ alone, we have on this slab

$$
 \int E(t_f)\psi(t_f)
 \le CD+\iint [E\psi_t+Q\psi_x-\eta''(k) k_x F\psi].            \tag{6}
$$

In fact the derivative of the coefficient in the relative residual contributes $\eta''(k)[k_t(v-k)+k_x(f(v)-f(k))]=\eta''(k)k_x F$ to its lower bound. All integrals in space are over the line.

On $\{\psi>0\}$, up to errors of total $L^1$ size $C\varepsilon$ by (5), we have $\psi_t=f(v)-f(k)-d$ and $\psi_x=k-v$. Off this set both derivatives vanish almost everywhere. The identity

$$
 E(f(v)-f(k))-(v-k)Q\le0                                      \tag{7}
$$

is minus $(v-k)^2$ times the covariance of $\eta'$ and $f'$ under the uniform law between $k$ and $v$. This follows by integrating $q'=\eta'f'$ and holds in either orientation. For Burgers with quadratic entropy the expression is $-(v-k)^4/12$. The last term of (6) is bounded above by $C(h/\tau)E$ on the positive set. Choose $A$ larger than twice this constant. We get

$$
 \int E(t_f)\psi(t_f)+\tfrac12\iint_{\psi>0} d E\le CD.         \tag{8}
$$

There is a complementary bound from the transport identity $\psi_t+b\psi_x=F-d$ on the positive set, with the same integrated errors. Because $b_x\le0$ and $\psi(0)=0$,

$$
 \int \psi(t_f)\le \iint_{\psi>0} F+C\varepsilon\le CD/h.       \tag{9}
$$

The last inequality uses $d\ge A h/(T+1)$. At the terminal time the spatial part of (5) and bounded slopes imply
$\int\psi(t_f)|\psi_x(t_f)|^2\le CD$ by (8). Integrating the derivative of $\psi^2$ from outside the support to a maximum, then using Cauchy–Schwarz with weight $\psi$, gives

$$
 h^4\le4\left(\int\psi(t_f)\right)\left(\int\psi(t_f)|\psi_x(t_f)|^2\right)
 \le C D^2/h.                                                  \tag{10}
$$

Taking $h=C_*D^{2/5}$ with sufficiently large fixed $C_*$ makes (10) impossible. Hence $\Phi-W<h$ at the target. The tilt cost is $Ah\log((t_*+h)/h)$. This proves the uniform primitive bound $|W-H|\le C D^{2/5}(1+|\log D|)$.

Finally $W_x$ and $H_x$ have bounded spatial variation, uniformly in time, by interpolation and scalar TV diminution. On a fixed interval containing both supports, replacing each derivative by its forward average over length $r$ costs $O(r)$ in $L^1$. The two averages differ in $L^1$ by at most $C\|W-H\|_\infty/r$ on a slightly enlarged interval. Optimize $r$ and apply (5) to obtain (4).
