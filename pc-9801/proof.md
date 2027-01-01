# Moving zeros and a fixed-label breakdown test for Hölder De Gregorio flows

Denis Titov · [PC-9801](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9801)

## 1. Scope and theorem

The criterion in the question holds. **The smooth finite-sign criterion is already in Zhenyu Sun, [Weak sign arcs, Theorem 8.1](https://hexagonmath.org/pdf/2612.01647v1).** The contribution here is an extension to transported Hölder data, with a fixed-label, one-sided, pointwise test on a reduced zero set. The proof uses a winding argument and does not require global smooth regularity.

Use period $2\pi$, normalized spatial integrals, and Hilbert multiplier $-i\,\mathrm{sgn}(n)$. Write
$$
\omega_t+u\omega_x=q\omega,\qquad q=u_x=H\omega,\qquad
\int u=0,\qquad m=\int\omega_0 .
$$
A time-dependent rotation accommodates another choice of the additive velocity constant. Rescaling the spatial coordinate and velocity by the same factor handles period $\pi$.

Let $0<\alpha<1$ and let $\omega_0$ be real and $C^\alpha$. We use transported solutions with locally bounded $C^\alpha$ norms, continuous in every lower positive Hölder exponent. Thus the increasing flow $X$, $X(0,a)=a$, has $X_t=u(t,X)$, $J=X_a>0$ and
$$
\omega(t,X(t,a))=\omega_0(a)J(t,a),\qquad
J_t=q(t,X(t,a))J .                                                     \tag{1}
$$
Section 2 supplies local existence, uniqueness and continuation in this class.

Let $Z=\{\omega_0=0\}$. Form $D$ by deleting from $Z$ every isolated zero with negative sign immediately to the left and positive sign immediately to the right. Keep all other zeros, including contacts, accumulation points and zero intervals. This is a compact set since the deleted points are relatively open in $Z$. Write $q_a(t)=q(t,X(t,a))$.

**Theorem.** If $0<T<\infty$ is a maximal forward time, there is one $b\in D$ such that
$$
q_b(t) \ge
\begin{cases}
|m|\cot(|m|(T-t)/2), &m\ne0,\\
2/(T-t), &m=0 ,
\end{cases}                                                              \tag{2}
$$
for all $0\le t<T$ with $|m|(T-t)<2\pi$. In particular, for a solution given up to $T$, each of the following is equivalent to continuation through $T$.

* For **each** $b\in D$, $\int_0^T(q_b)_+\,dt<\infty$.
* For **each** $b\in D$, $\liminf_{t\uparrow T}(T-t)q_b(t)<2$.

No uniformity over labels is required. If $D$ is empty the solution continues at every finite time. A further consequence for $D\ne\varnothing$ is the lifespan bound below, where $M=\max_{b\in D}q_b(0)$.
$$
T_{\max}\ge
\begin{cases}
2\,\mathrm{arccot}(M/|m|)/|m|,&m\ne0,\\
2/M,&m=0,\ M>0,\\
+\infty,&m=0,\ M\le0 ,
\end{cases}
$$
where the inverse cotangent takes values in $(0,\pi)$. This follows by using (2) at zero if $|m|T_{\max}<2\pi$ and is automatic outside that range.

## 2. Local class and approximation

We give details because the terminal argument uses smooth identities at a regularity where spatial differentiation of vorticity may fail. We use the classical boundedness of the circle Hilbert transform on $C^\beta$, $0<\beta<1$, and on $L^2$. For the former, subtract the center value in the cotangent kernel. For points distance $0<h<\pi/4$ apart, the local parts out to a common neighborhood of radius $3h$ cost $O([\omega]_\beta h^\beta)$. Outside it the kernel difference costs $O(h/r^2)$ at distance $r$, integrated against $[\omega]_\beta r^\beta$. Changing the subtracted constant there costs $O([\omega]_\beta h^\beta)$ since the integral of the shifted kernel over that exterior is bounded by oddness and comparable endpoint distances. Large $h$ follows from the supremum estimate. Splitting the same subtracted kernel at $(2+[\omega]_\alpha)^{-1/\alpha}$ gives
$$
\|q\|_\infty\le C_\alpha(1+\|\omega\|_\infty\log(2+[\omega]_\alpha)).            \tag{3}
$$

For clarity, smooth existence can be obtained by orthogonal Fourier truncation of the equation, truncating the initial data and projecting the right hand side. For each integer $k\ge3$ the energy estimate is
$$
\frac{d}{dt}\|\omega\|_{H^k}^2
\le C_k(\|q\|_\infty+\|\omega\|_\infty)\|\omega\|_{H^k}^2.
$$
Indeed the projections drop out of the pairings. Integrate the top transport term by parts. The other products at order $l\le k$ have the form $\partial^j q\,\partial^{l-j}\omega$. For $0<j<l$ use exponents $2l/j,2l/(l-j)$ and the one-dimensional Gagliardo–Nirenberg inequalities between $L^\infty$ and $H^l$, then weighted arithmetic-geometric mean. End terms use the displayed suprema directly. The order-three bound and Sobolev embedding give a common short interval. Higher orders then stay bounded there, with time derivatives bounded one order lower by the equation. Compactness in lower orders and a diagonal limit give the smooth solution. The same estimates allow a smooth restart as long as the two suprema stay bounded. Uniqueness also follows below.

For the smooth solution, (1) gives, with upper derivatives,
$$
\frac{d^+}{dt}\|\omega\|_\infty\le\|q\|_\infty\|\omega\|_\infty,\quad
\frac{d^+}{dt}[\omega]_\alpha\le
(1+\alpha)\|q\|_\infty[\omega]_\alpha+\|\omega\|_\infty[q]_\alpha.              \tag{4}
$$
Indeed follow any two particles and divide their vorticity difference by the power of their distance. Each of the two oriented arc lengths has logarithmic derivative bounded in modulus by $\|q\|_\infty$, so the estimate applies also to their minimum. Integrate this comparison before taking the supremum over pairs. With $W=\|\omega\|_\infty+[\omega]_\alpha$, (4) gives $W'\le C_\alpha W^2$ in the comparison sense. Thus smooth mollifications of any $C^\alpha$ datum have a common existence interval depending only on an upper bound for $W(0)$ and $\alpha$, with uniform $C^\alpha$ bounds there.

The velocities are bounded in $C^{1,\alpha}$, the maps and their inverses uniformly Lipschitz, and $J$ and $1/J$ bounded, by (1). The Jacobians are uniformly $C^\alpha$ in the label by integrating $q(t,X)$, and equicontinuous in time. Formula (1) and the inverse flow give uniform space-time equicontinuity of $\omega$. Compactness and interpolation give convergence along a subsequence in space $C^\beta$ uniformly in time for any $0<\beta<\alpha$. Thus $q$ converges uniformly too, and (1) passes to the limit. The limit solves $\omega_t+(u\omega)_x=2q\omega$ distributionally. The mean is conserved since $\int\omega H\omega=0$.

Here is a uniqueness check with no derivative of the initial datum. For lifts $X,Y$ of two such flows on a common compact time interval set $\delta=\|X-Y\|_{C^1}$, using the difference of the lifts. All constants in the next estimates may use the interval's uniform bounds. The lifts have $X(a+2\pi)=X(a)+2\pi$ and likewise for $Y$. If both derivatives are bounded below by $c_0>0$, an arc of length $h\le\pi$ has image length between $c_0 h$ and $2\pi-c_0\pi$, using the complementary arc for the upper bound. Here $J_X$ is bounded in $L^\infty_t C^\alpha_x$ and the logarithmic modulus at zero is defined by continuity. The velocity along $X$ is
$$
\int 2\log|2\sin((X(a)-X(b))/2)|\,\omega_0(b)J_X(b)^2\,\frac{db}{2\pi}.
$$
The kernel has derivative $\cot(s/2)$ and mean zero. Interpolating between the two lifts preserves the positive derivative bounds. The corresponding change in the log kernel is $O(\delta)$ since the change in the argument is $O(\delta\,\mathrm{dist}(a,b))$ using the closest lifts. This bounds the velocity difference by $C\delta$.

For the strain along $X$, put $v_X=\omega_0 J_X$ and use
$$
\int\cot((X(a)-X(b))/2)\,[v_X(b)-v_X(a)]J_X(b)\,\frac{db}{2\pi}.
$$
Changing the kernel and weight $J_X$ to those for $Y$ costs at most $C\delta$ by integrating $C\delta\,\mathrm{dist}(a,b)^{\alpha-1}$. The remaining difference uses $v_X-v_Y$, of sup norm $O(\delta)$ and bounded $C^\alpha$ norm. Split at distance $\delta^{1/\alpha}$ for $0<\delta<1/2$ to bound it by $C\delta\log(e/\delta)$. Using (1) for the two derivatives gives the same modulus for the difference of the two flow velocities in $C^1$. Since $\int_{0+}ds/(s\log(e/s))=\infty$, the integral comparison from equal initial maps gives uniqueness.

A bounded $W$ allows restart uniformly before an endpoint. In fact a bound on $\|\omega\|_\infty$ suffices by (3)–(4), since then $\log(2+W)$ has at most linear growth in itself. Formula (4) in integral form applies directly to transported solutions. Smooth solutions retain smoothness by the energy estimate. On each compact subinterval of existence one may use smooth approximations throughout. Use the following stopping argument before restarting. The spatial Hölder seminorm is measurable in time by taking the supremum over a countable dense set of distinct pairs. For mollified data stop when the supremum first exceeds the given solution's compact-interval bound by one. Equations (3)–(4) bound $W$ uniformly up to that stop. A subsequence with convergent stopping times would converge uniformly up to the limiting stop by the same equicontinuity (extend constantly for compactness), contradicting uniqueness and the excess of one. This justifies every approximation below.

## 3. From breakdown to a zero label

For smooth solutions let $u_n$ be the Fourier coefficients. We use the pressure identity in [Sun, Global regularity, §2, (2.1)](https://hexagonmath.org/pdf/2612.05437v1). For transparency, the computation is
$$
(\partial_t+u\partial_x)q
=\tfrac12(q^2-\omega^2+m^2)-P,\qquad
P=2\sum_{l\ge1}(2l-1)\left|\sum_{n\ge l}u_n e^{inx}\right|^2 .
$$
Indeed $\omega+iq$ has no negative frequencies and constant term $m$. Squaring gives $H(\omega q)=(q^2-\omega^2+m^2)/2$. Since $\omega_x=-Hu_{xx}$, the other terms are $u u_{xx}+H(uHu_{xx})$. In their negative, like signs cancel. Pairing frequencies $n,-j$ in both orders for $n,j>0$ gives $2\min(n,j)^2 u_n\bar u_j e^{i(n-j)x}$, including the zero output when $n=j$. Sum the first $\min(n,j)$ odd integers to obtain $P$.

Two consequences pass to the Hölder limit without defining $P$ there. First, for every $\nu>0$ with $\nu\ge|m|$ and $s<t$,
$$
\arctan(q_a(t)/\nu)-\arctan(q_a(s)/\nu)\le \nu(t-s)/2.                    \tag{3.1}
$$
This follows by differentiation for smooth data and passage at fixed times with mean-preserving mollification. Second, write $y=J^{-1/2}$, so $y_t=-q_a y/2$. In the smooth case
$$
y_{tt}+\tfrac14m^2 y = \frac{\omega_0(a)^2}{4y^3}+\tfrac12 P(t,X)y .
$$
On any short terminal interval $[s,T)$ with $|m|(T-s)<\pi$, put $c=\cos(|m|(t-s)/2)$, $\sigma=\int_s^t c^{-2}d\tau$ and $y=cY(\sigma)$. Then the left side equals $Y''/c^3$, so $Y''\ge\omega_0(a)^2/(4Y^3)$. While $Y$ decreases,
$$
(Y')^2+\omega_0(a)^2/(4Y^2)
$$
is nonincreasing, by multiplication by $2Y'\le0$. Convexity implies that any increasing portion follows a minimum or starts at the initial time. It follows for all $t\in[s,T)$ that
$$
\frac{|\omega_0(a)|}{2Y(\sigma)}
\le\left(y_t(s,a)^2+\frac{\omega_0(a)^2}{4y(s,a)^2}\right)^{1/2}.           \tag{3.2}
$$
The end values in this inequality converge by §2 on each compact interval. The right side in the limit is uniformly bounded in $a$ for fixed $s$, and $c$ is bounded below by a positive constant up to $T$.

If continuation fails, §2 provides $t_j\uparrow T$ and labels $a_j$ with $|\omega(t_j,X(t_j,a_j))|\to\infty$. By (1), $y(t_j,a_j)\to0$. By (3.2), $\omega_0(a_j)\to0$. Take a subsequence $a_j\to a\in Z$. Also
$$
\int_s^{t_j}q_{a_j}(\tau)\,d\tau=2\log(y(s,a_j)/y(t_j,a_j))\to\infty .
$$
Hence there are times $s_j\in[s,t_j]$ with $q_{a_j}(s_j)\to+\infty$. Necessarily $s_j\to T$ by local boundedness. Applying (3.1) backwards from $s_j$ to any fixed $t<T$ and passing to the limit yields
$$
\arctan(q_a(t)/\nu)\ge\pi/2-\nu(T-t)/2 .                         \tag{3.3}
$$
For $m\ne0$ use $\nu=|m|$ and invert in the interval specified in (2). For $m=0$ let $\nu\downarrow0$ in $q_a(t)\ge\nu\cot(\nu(T-t)/2)$. This proves (2) so far with $a\in Z$.

## 4. Removing upward crossings

Here is a static fact for any real $C^\alpha$ function $w$ on the circle with a nonempty zero set. The maximum of $Hw$ on its zeros is attained at a zero other than an isolated strict upward crossing.

Indeed the boundary trace $F=Hw-iw$ extends holomorphically to the disk and continuously to the boundary. Its negative Fourier coefficients vanish, and the radial Poisson integrals converge uniformly. Suppose all maximizers are isolated upward crossings. The complement of these types of crossings in the zero set is compact, so its maximum is strictly lower (use $-\infty$ for the empty set). Above any intermediate level the closed set of zeros with $Hw$ at least that level is finite by compactness and isolation. We may therefore choose a real level $R$ strictly between the two maxima avoiding all values on zeros, by increasing the intermediate level a little. The curve $F-R$ avoids zero. It meets the positive real ray at a finite nonempty set, every time passing from the upper to the lower half-plane as the parameter increases. Its winding is negative. Begin the parametrization at a point off the finite set of ray crossings. This sign count only uses strict signs on the two sides, as is seen by using argument in $(0,2\pi)$ off the ray and continuing across each crossing. On the other hand inner circles sufficiently near the boundary give the same winding by uniform approximation, and the argument principle makes it nonnegative. This contradiction proves the fact.

Now consider the $a\in Z$ from §3. At any sequence $t_j\uparrow T$ its reading tends to $+\infty$. By the static fact and orientation and sign preservation in (1), we can pick $b_j\in D$ with $q_{b_j}(t_j)\ge q_a(t_j)$. Pass to one subsequence $b_j\to b\in D$. Repeat (3.3) with these late readings. The same $b$ works at **every** earlier fixed $t$, by continuity in the label at that $t$. This gives (2) and proves both continuation tests because extension bounds all readings and the right side of (2) is asymptotic to $2/(T-t)$.

For smooth data the smooth and transported maximal times agree. Uniqueness gives agreement up to the earlier endpoint, and the smooth energy bound on any compact subinterval of the transported existence interval excludes an earlier smooth endpoint. For smooth data with finitely many simple zeros, differentiating (1) in the label at a zero gives the preserved slope. The image of $D$ is then exactly $N_-(t)$. A finite maximal time would force divergence even of the integral of the positive part along one such trajectory. A smooth extension bounds the sum of absolute values, with the number of terms fixed. This proves the requested equivalence, including the empty sum.

## 5. Relation to the literature

* [Jiajie Chen, §7, (7.1)](https://arxiv.org/pdf/2107.04777) gives the proposed criterion. Theorem 3 supplies finite-time singular examples in Hölder regularity for each exponent below one, in a symmetry class. The [Hou–Qin–Song paper](https://arxiv.org/abs/2611.36523) listed on the card provides related regularity context.
* Sun's [Theorem 8.1](https://hexagonmath.org/pdf/2612.01647v1) already implies the smooth sign-changing case, with substantial flexibility in the arcs. See also Sun's [finite-zero theorem](https://hexagonmath.org/pdf/2612.05422v1) and [Theorem 1.1 for all smooth data](https://hexagonmath.org/pdf/2612.05437v1). We use the pressure calculation and the cosine change of variables from this line of work. No global-regularity claim from these preprints is needed as an input.
* A [fixed-label argument for arbitrary smooth data](https://itsdavis.com/solved-conjectures/results/de-gregorio-circle/proof/) gives a terminal strain obstruction and a separate primitive test. We make no priority claim for selecting a fixed zero, for the Riccati comparison itself, or for a smooth-data answer. The point here is the reduced observation set via winding, together with pointwise-in-label continuation and (2) for transported $C^\alpha$ data with arbitrary mean and unrestricted zero set. No optimality of the coefficient over actual singular solutions is asserted.
