# Full harmonic measure of escape at positive hyperbolic step

## 1. Statement and prior scope

Let $f$ be transcendental entire, $U$ a Baker domain of period $p$, and $R=f^p$. Suppose that for an interior point the successive hyperbolic distances under $R$ tend to a positive number. Then

$$
\omega_U\bigl(z,\{\xi\in\partial U\cap\mathbb C:\ |f^n(\xi)|\longrightarrow\infty\}\bigr)=1
\qquad(z\in U).
$$

The degree of $R:U\to U$ is arbitrary. This answers [PC-14991](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14991) affirmatively. In the wording of [Bergweiler and Rempe, arXiv:2507.11370, Question 6.43](https://arxiv.org/pdf/2507.11370), the finite-degree hypothesis is unnecessary. The earlier [Barański–Fagella–Jarque–Karpińska theorem A and its discussion](https://arxiv.org/abs/1511.02897) cover finite degree and extension at the Denjoy–Wolff point. See also [Jové, §1 and Example 4.6](https://doi.org/10.1017/etds.2026.10394) for the boundary problem and a singular example.

In the hyperbolic and simply parabolic cases this also gives density of escaping points in the finite boundary, since harmonic measure has full support there. For the support assertion, near any finite boundary point one can place a small disk meeting the complement in a nondegenerate continuum (use boundary bumping in the connected spherical complement). Such a continuum has positive logarithmic capacity. Brownian motion from a nearby interior point has positive probability to hit it before leaving a slightly larger disk, hence to exit the domain in that larger disk. Transfer positivity to every interior point by Harnack. This consequence is not needed below.

The key steps here are almost sure convergence in *moving* coordinates and a boundary estimate in windows of bounded overlap. The first uses nested sigma fields, the second uses only the finite spherical area of a conformal map.

## 2. A boundary convergence lemma

Write $m$ for normalized length on the unit circle. Suppose $H_n:\mathbb D\to\mathbb D$ are inner, fix zero and converge locally uniformly to a nonconstant $H$. Assume the completed sigma fields $\mathcal F_n=\sigma(X_n)$ of their boundary values $X_n=H_n^*$ on $(\partial\mathbb D,m)$ decrease. Then $X_n$ converges almost surely, and its limit has law $m$.

Indeed each $X_n$ has law $m$, by taking the means of all its positive powers and their conjugates. Choose the least $k\ge1$ with $[z^k]H=a\ne0$. For the coordinate $\zeta$ on the circle,

$$
\mathbb E[\zeta^k\mid\mathcal F_n]
=\sum_{j=1}^k\overline{[z^k](H_n(z)^j)}\,X_n^j.                 \tag{1}
$$

To see this, the integer powers of $X_n$ are an orthonormal basis in $L^2(\mathcal F_n)$. For nonpositive indices the inner product is the mean of an analytic product vanishing at zero. For positive indices the inner product is the conjugated Taylor coefficient displayed above, zero when $j>k$. Completeness follows by pulling back the Fourier basis under $X_n$.

The right side differs from $\bar a X_n$ by a quantity tending uniformly to zero off a common null set, by local convergence and the order of the zero of $H$. The left side converges almost surely by the reverse martingale convergence theorem for decreasing sigma fields (Lévy’s downward theorem, applied separately to the two bounded real components). This proves convergence. The limit has the same law by bounded convergence against continuous functions. In particular the argument needs no nonvanishing assumption on $H'(0)$.

## 3. Normalized inner iterates

Baker domains of entire functions are simply connected (see [Bergweiler–Rempe, §6](https://arxiv.org/abs/2507.11370)). Choose a conformal map $\phi:\mathbb H\to U$ from the upper half-plane taking $i$ to the designated interior point. The associated map $g=\phi^{-1} R\phi$ has no interior fixed point. By a change of coordinates fixing $i$, put its Denjoy–Wolff point at infinity. Put $C(w)=(w-i)/(w+i)$ and $\Phi=\phi C^{-1}$, with juxtaposition of maps here denoting composition. The disk map $G=CgC^{-1}$ is inner. In fact $\Phi$ has finite boundary limits almost everywhere, in $\partial U$, and an interior limit of $G$ there would put the image under $R$ of a Julia point inside $U$, which is impossible. The same reasoning works for $G^n$. Here we use that $U$ is also an invariant Fatou component of $R$ and its finite boundary lies in the Julia set. For the standard inner-function setup see [Barański et al., §2](https://arxiv.org/pdf/1511.02897).

We detail the boundary composition rule to avoid requiring any regularity of the boundary. If $B$ is inner, the law of $B^*$ under $m$ is Poisson measure at $B(0)$, by testing Fourier powers. If $F\in H^q(\mathbb D)$, $q>0$, then
$(F\circ B)^*=F^*\circ B^*$ almost everywhere. Indeed approximate $F$ by polynomials in $H^q$. Composition is bounded in the $q$-power integral by the maximum Poisson density at $B(0)$, by composing the Poisson majorant of $|F|^q$ with $B$ and taking means. The same bound on boundary compositions follows from the law just given. Pass to the limit from polynomials. We use the classical Hardy facts of polynomial density, the boundary norm theorem and membership of univalent functions in $H^q$ for $0<q<1/2$ (e.g. Duren, *Theory of $H^p$ Spaces*). Hence, simultaneously for all $n$,
$$
R^n(\Phi^*(\zeta))=\Phi^*((G^n)^*(\zeta))                        \tag{2}
$$
almost surely. We used continuity of the entire iterate at finite points on the left. The same rule gives the boundary composition of the disk iterates.

Set
$$
z_n=g^n(i)=x_n+i y_n,\quad L_n(w)=(w-x_n)/y_n,\qquad
H_n=C L_n g^n C^{-1}.
$$
These inner maps fix zero. Their boundary fields are decreasing, since the coordinate changes are invertible and $(G^{n+1})^*=G^*\circ(G^n)^*$ almost surely. By Pommerenke's normalized iteration theorem, in the form of [Poggi-Corradini, Theorem A](https://arxiv.org/pdf/math/0511584), $L_n g^n$ converges locally uniformly in $\mathbb H$, and
$$
a_n=y_{n+1}/y_n\to A,\qquad b_n=(x_{n+1}-x_n)/y_n\to b,
$$
where either $A>1$ or $A=1$ and $b\ne0$. These ratios are the coefficients of $L_n L_{n+1}^{-1}$. The limit map takes $i$ to $i$ and $g(i)$ to $b+iA\ne i$, so it is nonconstant. For an automorphism fixing infinity the same assertions follow immediately by affine iteration.

By §2 the real variables
$$
S_n=C^{-1}(X_n)
$$
converge almost surely to a finite $S$. Both $S_n$ and $S$ have density $1/(\pi(1+s^2))$. The exceptional circle point $1$ has zero probability. In particular (2) becomes
$$
R^n(\Phi^*)=\phi^*(x_n+y_n S_n)                                    \tag{3}
$$
almost surely, where the right side uses angular limits on the line.

## 4. Windows in the half-plane

For bounded compact real intervals $J$ consider
$$
Q_n(J)=\{x_n+y_n(s+it):s\in J,\ 0<t<1\}.
$$
We can cover almost every possible limit $S$ by interiors of countably many $J$ for which these regions have bounded multiplicity in $n$.

* If $A=1$, take all $[-K,K]$ with positive integer $K$. Consecutive left endpoints $x_n-K y_n$ differ by $y_n(b_n-K(a_n-1))$ and right endpoints by $y_n(b_n+K(a_n-1))$. Thus both endpoints eventually move in the same direction. For fixed integer $l$ with $l|b|>2K$, the center displacement from $n$ to $n+l$, divided by $y_n$, tends to $lb$, and $y_{n+l}/y_n\to1$. Intervals $l$ steps apart are therefore eventually disjoint. Monotonicity gives bounded overlap for the entire sequence.
* If $A>1$, $x_n/y_n\to c=b/(A-1)$ by the recursion $r_{n+1}=(r_n+b_n)/a_n$ for $r_n=x_n/y_n$. Indeed the error from $c$ contracts by an eventual factor less than one with an additive error tending to zero. Use all compact intervals with rational endpoints avoiding $-c$. For each, the absolute real coordinate in $Q_n(J)$ lies between $c_J y_n$ and $C_J y_n$ with $c_J>0$ eventually. Since $y_n$ grows at least geometrically eventually, the overlap is bounded. The omitted value has zero probability.

## 5. Finite area and escape

Use the spherical length element $|dw|/(1+|w|^2)$ and its distance $d_s$. Put $\phi^\#=|\phi'|/(1+|\phi|^2)$. Univalence gives
$\int_{\mathbb H}(\phi^\#)^2\,dA\le\pi$.
For almost every $s$ in one fixed window, the distance $D_n(s)$ between $\phi^*(x_n+y_ns)$ and $\phi(x_n+y_n(s+i))$ satisfies
$$
D_n(s)^2\le \int_0^1 y_n^2(\phi^\#(x_n+y_n(s+it)))^2\,dt .
$$
This is Cauchy–Schwarz along a vertical segment, taking the endpoint limit. Therefore
$$
\sum_n\mathbb E[{\bf1}_{\{S_n\in J\}}D_n(S_n)^2]
\le \frac1\pi\sum_n\int_{Q_n(J)}(\phi^\#)^2\,dA<\infty.          \tag{4}
$$
The marginal law of $S_n$ suffices. Take the common full-measure set over the countable list. On it, almost surely $S$ lies inside some $J$ and $S_n$ eventually stays there, so $D_n(S_n)\to0$.

On the top edge of any fixed window $\phi(x_n+y_n(s+i))\to\infty$ uniformly for $s\in J$. Here are details. The maps $w\mapsto\phi(x_n+y_n w)$ omit two distinct fixed finite points outside $U$ and infinity. They form a normal family by Montel's theorem. Their values at $i$ tend to infinity by the Baker property. A spherical subsequential limit must be identically infinity, by Hurwitz applied to reciprocals after subtracting an omitted finite point. This proves the required uniform convergence. Equation (3) and (4) now give $R^n(\Phi^*)\to\infty$ almost surely.

The boundary law of $\Phi^*$ is harmonic measure at $\phi(i)$, and harmonic measures from all interior points are mutually absolutely continuous. If a subsequence of the full orbit stayed in a compact disk, applying at most $p-1$ more steps to round up to multiples of $p$ would keep a subsequence of the return orbit in a finite union of compact images. This contradiction completes the proof.

The positive step is essential to this argument. At zero step the normalized limit can be constant and the window proof does not apply. No claim about arbitrary doubly parabolic domains is made.
