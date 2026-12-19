# Uniform expansion of the signed strips

Use (2)–(6) of [proof.md](proof.md). All estimates below are for any prescribed finite order, uniformly in observation time. We call a contribution negligible if for every fixed $P$ it is $O(h^P)$. Cutoffs away from $a$ times a scaled Schwartz coefficient, even after any fixed number of derivatives, are negligible.

## 1. Differentiation and control of actual displacements

After removing $w$, the kernel of the time derivative for $T\le0$ is
$$
 K_T(u,v)=\delta(T-u)+\tfrac12(T-u)_+^{-1/2}\sqrt{v-T}
                    -\tfrac12(T-u)_+^{1/2}/\sqrt{v-T}.
 \tag{7}
$$
For $T\ge0$ take the **negative** time derivative. Its kernel is
$$
 K_T(u,v)=\delta(v-T)+\tfrac12(v-T)_+^{-1/2}\sqrt{T-u}
                    -\tfrac12(v-T)_+^{1/2}/\sqrt{T-u}.
 \tag{8}
$$
All unsuffixed square roots here have argument bounded away from zero on the relevant half of the observation interval. Both formulas follow distributionally, with no delta from the continuous square root. We only need $|T|\le.85$.

Suppress cell indices. Since $|U'|=1$ and the orientation of an upper or lower strip gives the sign $\tau$, its exact contribution before the optional output multiplier $q_\tau(x)$ is
$$
 h^{-M}\int_{-h^M}^{h^M} J(\lambda,T)\,d\lambda,\qquad
 J=\int_I \tau f(y)w(U(y),V_\lambda(y)) K_T(U(y),V_\lambda(y))\,dy,\quad
 V_\lambda=H+\lambda f .
 \tag{9}
$$
Here $y$ is an arc parameter. The formula holds for either sign of $f$. For $|\lambda|\le h^M$, $|V_\lambda'|$ is bounded below and all factors involving $f$ are compactly supported inside $I$ in the integrand. Changing variable to $V_\lambda(y)$ in (8), or $U(y)$ in (7), first shows smooth dependence on $\lambda$ and yields continuous outputs.

Uniformly,
$$
 |\partial_\lambda^m J|\le C_m h^{-2m}.
 \tag{10}
$$
Indeed, the differentiated expression has $f^{m+1}$ times the $m$-th $v$ derivative of $w K_T$. For (7) there is no singular derivative in $v$. For (8) move each derivative of a singular factor $S(V_\lambda-T)$, including the delta, onto the smooth amplitude by integrating by parts using $(V_\lambda')^{-1}\partial_y$ on that factor alone. The original undifferentiated singularities have uniformly bounded integrals on $I$, including the delta by monotonicity. Each spatial derivative on $f$ costs at most $O(h^{-2})$ and the $l$-th derivatives of $1/V_\lambda'$ are $O(h^{-2l})$ by the product rule and $|\lambda|\le h^{10}$. The same estimates hold for the smooth factors. This proves (10).

Taylor expansion through degree $2j_0+1$ in (9) now gives terms
$$
 \frac{2h^{2Mj}}{(2j+1)!}\partial_\lambda^{2j}J(0,T),
 \quad 0\le j\le j_0,
$$
with uniform remainder $O(h^{(M-2)(2j_0+2)})$. The linear term is precisely $\int_I A(y)K_T(U(y),H(y))\,dy$. At positive $j$ there are $2j+1$ amplitude factors, possibly differentiated, and only smooth geometry at $\lambda=0$ apart from the basic singularities in (7),(8). After the integrations by parts at most $2j$ spatial derivatives have been applied. Therefore these nonlinear terms start at order at least $(2M-4)j=16j$ and have only odd harmonics. This count applies to the finite Taylor coefficients. No harmonic claim about the exact Taylor remainder is necessary.

If $T$ is outside the corresponding contact windows, or a cell belongs to the other disjoint window on that side, the localized kernels are uniformly smooth or zero. There is fixed clearance because the strip support lies inside the windows with a margin. Integrating each nonzero harmonic by parts gains at least one power of $h$ per derivative, as its phase gives $h^2/k$ and the scaled envelopes cost $h^{-1}$ each time. Combining with arbitrarily long Taylor expansions proves negligibility there.

## 2. Endpoint expansions inside the windows

We give the linear computation first. Take a positive odd $k$, a single envelope $b$ and factor $e^{ik(x-a)/h^2}$ from the output. The row delta samples $y=x$. The column delta samples $y=x_*$ solving $H(x_*)=Y_\tau(x)$ and has multiplier $q_\tau(x)/|H'(x_*)|$. Only a fixed neighborhood of the active arcs matters. On the plateau of $\chi_0$ we have
$$
 x_*=x-h^3 d_{s\tau}(x)+O(h^6),\qquad d_{s\tau}(x)=c_{s\tau}/Y_\tau'(x).
 \tag{11}
$$
The multiplier is $1+O(h^3)$. The root has a smooth expansion to every order by implicit differentiation. In transition regions the end values of the localized envelopes and their derivatives are negligible. One can equivalently retain $\chi_0$ in (11) before localization.

The one-sided integrations in (7),(8) use respectively $y=x-s z$ and $y=x_*-\tau z$, $z>0$. These give phases with factor $\exp(-ik\sigma z/h^2)$, with $\sigma=s,\tau$ respectively. Near zero the two singular orders are $z^{-1/2}$ and $z^{1/2}$ times smooth factors. Indeed in the second case $(H(x_*-\tau z)-H(x_*))/z$ is smooth and bounded below. For the $z^{-1/2}$ term, after including the output multiplier, the endpoint factors are
$$
 \tfrac12\sqrt{L_{s\tau}(x)}+O(h^3),\qquad
 \tfrac12\sqrt{q_\tau(x)L_{s\tau}(x)}+O(h^3),\qquad L_{s\tau}=Y_\tau-U_s .
$$
For example the latter factor before expansion is $q_\tau(x)\sqrt{Y_\tau(x)-U_s(x_*)}/(2\sqrt{|H'(x_*)|})$.

Here are uniform remainder details. Localize $z$ near zero with a fixed smooth cutoff, treating the complement by repeated integration by parts. Take $z^{-1/2}$ out and include an extra $z$ in the amplitude for the second singularity. Expand the smooth amplitude including its envelope to degree $l$ at zero, multiplying the Taylor polynomial by a fixed cutoff equal to one near zero. The remainder before the singular factor has $m$-th derivative bounded by $C_l h^{-l-1}z^{l+1-m}$ for $m\le l+1$ on the fixed support. This follows from Taylor's formula and the cost $h^{-1}$ per derivative after removing the carrier. Integrating by parts $l+1$ times gives no boundary terms and leaves an integrable $z^{-1/2}$ majorant times $O(h^{l+1})$. Each cutoff monomial $z^{n-1/2}$ contributes, up to negligible terms,
$$
 \Gamma(n+1/2)e^{-i\sigma\pi(n+1/2)/2}(h^2/k)^{n+1/2}.
$$
This follows by exponential damping, then taking the limit. The tail removed by the cutoff has arbitrarily high integrable derivatives, so repeated integration by parts there gives the stated error. Smooth extensions of the graphs by a fixed margin can be used near window ends since the envelopes vanish there.

In particular the next envelope term from $b((y-a)/h)$ has relative coefficient $ih/(2k)$ times $b'$ on either side. Variation of a smooth factor with $z$ costs at least $h^2$ relative to the first singular term. The $z^{1/2}$ term begins at absolute order $h^3$. The column also has the phase $e^{-ikh d+O(h^4)}$ and envelope translation $-h^2 d+O(h^5)$ in $X$ from (11).

## 3. Matrix of the first orders

Let $M_0$ map four cell values to the two row sums followed by the two column sums. Give each cell its own input envelope. Define
$$
 B^r_{s\tau}=\frac{\sqrt\pi}{2\sqrt k}e^{-is\pi/4}\sqrt{L_{s\tau}},\qquad
 B^c_{s\tau}=\frac{\sqrt\pi}{2\sqrt k}e^{-i\tau\pi/4}\sqrt{q_\tau L_{s\tau}}.
$$
The matrix $B(x,k)$ places $B^r_{s\tau}$ in row $s$ and $B^c_{s\tau}-ikd_{s\tau}$ in column-output $\tau$ of the input cell $(s,\tau)$, zero elsewhere. Define $E(k)$ with only the column-output entry per cell
$$
 -k^2d_{s\tau}^2/2-ikd_{s\tau}B^c_{s\tau},
$$
evaluated at $a$. In the following formula all matrices and derivatives are evaluated at $(a,k)$, extending positive $k$ to a real variable for differentiation. The linear output with carrier removed is
$$
 M_0 b+hB b+h^2\big(X B_x b-iB_k b'+E b\big)+\cdots .
 \tag{12}
$$
In particular $-i\partial_k(-ikd)=-d$ accounts for the envelope translation. Every fixed further order is a sum of derivatives of Schwartz envelopes times polynomials in $X$. To see uniformity, Taylor expand smooth coefficients at $x=a$ with $x-a=hX$. Every power of $X$ in the remainder is absorbed by Schwartz decay, also after a uniformly bounded shift in $X$. The endpoint calculation applies to every nonlinear Taylor coefficient from part 1 after factoring out its explicit powers of $h$ and collecting products at their summed frequency. Negative harmonics follow by conjugation. This yields the claimed uniform expansions to arbitrary finite order, with finite harmonic support at each order for inputs of the form (5).
