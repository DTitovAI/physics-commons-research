# A sector estimate for complex Schrödinger operators below moment one

Denis Titov · Independent researcher · PC-90496

## 1. Result

Take $d\ge1$, $1/2<\gamma<1$, $p=d/2+\gamma$, $V\in L^p(\mathbb R^d;\mathbb C)$ and $\hbar>0$. Use the form sum $H=-\hbar^2\Delta+V$ in the question. Write $s(z)=\mathrm{dist}(z,[0,\infty))/|z|$ off the slit. For every $0<\tau\le1$ the discrete eigenvalues, with algebraic multiplicities, satisfy

$$
 \sum_{s(E)\ge\tau}|E|^\gamma
 \le C_{d,\gamma}\,\tau^{-p}\hbar^{-d}\int |V|^p. \tag{1}
$$

Consequently for every $\sigma>d/2$,

$$
 \sum_E |E|^{-\sigma}\mathrm{dist}(E,[0,\infty))^{\gamma+\sigma}
 \le C_{d,\gamma,\sigma}\hbar^{-d}\int |V|^p. \tag{2}
$$

In fact one can replace the summand on the left by
$|E|^\gamma s(E)^p f(\log(1/s(E)))$ for any nonnegative nonincreasing integrable $f$ on $[0,\infty)$ with $f(0)<\infty$, with constant $C_{d,\gamma}(f(0)+\int f)$. Indeed on $2^{-k-1}<s\le 2^{-k}$ use (1) at $2^{-k-1}$ and sum $2^p f(k\log 2)$ over $k\ge0$. Take $f(u)=e^{-(\sigma-d/2)u}$ for (2).

This gives an affirmative answer to [Cuenin and Frank, Question 1](https://arxiv.org/abs/2409.11285) throughout the indicated upper part of the sublinear range. The lower part, including $\gamma=1/2$, remains open in this argument. A broader statement was proposed in [Bögli and Petpradittha, v1, Theorem 12](https://arxiv.org/abs/2602.02359v1). Their [revised paper](https://arxiv.org/abs/2602.02359v4) gives counterexamples to the abstract counting principle used there. The proof below uses a different route and claims only the indicated exponents. The summation retains the single local integral even for spatially separated wells. See [Bögli and Petpradittha, Theorem 2.1 and Corollary 2.3](https://arxiv.org/abs/2510.02288) for the obstruction to nonintegrable weights in dimensions at least two.

The proof uses a harmonic function on a sector of aperture $\pi/\gamma$. It will suffice to bound an integral on each of two rays. Two different trace ideal exponents, used on different parts of the potential at each radius, avoid a logarithm in this integral.

## 2. An integrated ray bound

Let $H_0=-\hbar^2\Delta$, $R=(H_0-z)^{-1}$, $S=(H_0-z)^{-1/2}$ with the principal square root, and
$T(z)=S V S$. Both multipliers here use $z$, including the one on the left. We interpret the product by splitting the absolute value of $V$ into two square roots and putting the phase in between. Denote by $\mathfrak S_q$ the Schatten class. If $z=r e^{i\theta}$, $h=s(z)$, $q>\max(1,d/2)$ and $W\in L^q$, then

$$
 \|S W S\|_{\mathfrak S_q}^q
 \le C_{d,q}\hbar^{-d} r^{d/2-q}h^{1-q}\int |W|^q . \tag{3}
$$

Indeed, apply the Kato–Seiler–Simon inequality with exponent $2q$ to each half and Schatten Hölder to the product. The multiplier inequality
$\|a(x)b(-i\nabla)\|_{\mathfrak S_l}\le (2\pi)^{-d/l}\|a\|_l\|b\|_l$ for $l\ge2$ follows by complex interpolation between the Hilbert–Schmidt kernel formula and the operator norm estimate (use powers $l w/2$ of the absolute values at strip parameter $w$ with fixed phases, initially for simple functions). The momentum integral is
$\hbar^{-d}r^{d/2-q}\int_{\mathbb R^d}||\eta|^2-e^{i\theta}|^{-q}d\eta$.
In $u=|\eta|^2$ the tails $u<1/2$ and $u>2$ are bounded uniformly. On the intervening interval use $|u-e^{i\theta}|\gtrsim |u-1|+h$ and integrate. This proves (3). The same factorization, or local power series for the free multipliers about any point off the slit, gives an analytic compact family $T$ in $\mathfrak S_p$.

Here $p$ is never an integer. Set $m=\lceil p\rceil$ and choose

$$
 \max(1,d/2,m-1)<q_-<p<q_+<m.
$$

For a finite rank orthogonal projection $P$ put $T_P=PTP$ on its range, and use the regularized determinant
$$
 D_P(z)=\det(I+T_P)\exp\left(\sum_{\ell=1}^{m-1}
                  \frac{(-1)^\ell}{\ell}\operatorname{tr}T_P^\ell\right).
$$
For any $h=s(e^{i\theta})>0$ we claim
$$
 \int_0^\infty r^{\gamma-1}\log^+|D_P(r e^{i\theta})|\,dr
 \le C_{d,\gamma}\hbar^{-d} h^{1-p}\int |V|^p. \tag{4}
$$
All constants are independent of the compression.

To see this, write $\Phi(x)=\min(x^{q_-},x^{q_+})$ for $x\ge0$. The scalar factor at an eigenvalue $w$ has positive log modulus bounded by $C\Phi(|w|)$, by cancellation through degree $m-1$ near zero and polynomial growth of the log upper bound at infinity. Passing to singular values $s_j$ gives
$$
 \log^+|D_P|\le C\sum_j \Phi(s_j(T_P)).
$$
For clarity, use $G(x)=\int_0^x\Phi(v)\,dv/v$, comparable to $\Phi$. The function $G(e^t)$ is increasing and convex. Products of the $k$ largest eigenvalue moduli are bounded by products of the $k$ largest singular values, by the spectral radius bound on the $k$th exterior power. Thus the log partial sums compare, and so do sums of $G$ (integrate the positive-part inequalities for those logs, with $G(0)=0$).

Split $V=W_-+W_+$ at this particular $r,h$, with $W_-=V\,1_{\{|V|>rh\}}$. The singular-value inequality $s_{2j-1}(A+B)\le s_j(A)+s_j(B)$ and $\Phi(2x)\le 2^{q_+}\Phi(x)$ bound the last sum by a constant times
$\|SW_-S\|_{\mathfrak S_{q_-}}^{q_-}+\|SW_+S\|_{\mathfrak S_{q_+}}^{q_+}$.
The two pieces are in the indicated spaces by $V\in L^p$. Apply (3) and integrate the nonnegative bounds in either order. At a point with $v=|V(x)|>0$, the two contributions, up to constants and $\hbar^{-d}$, are
$$
 v^{q_-}h^{1-q_-}\int_0^{v/h}r^{p-q_--1}\,dr
 +v^{q_+}h^{1-q_+}\int_{v/h}^\infty r^{p-q_+-1}\,dr
 =v^ph^{1-p}\left(\frac1{p-q_-}+\frac1{q_+-p}\right).
$$
At $v=0$ the contributions vanish. This proves (4).

## 3. A sector with two controlled sides

Use increasing finite dimensional subspaces with dense union spanned by vectors with smooth compact Fourier support away from zero. Such a sequence exists by density and separability. In each compression the entries of $T_P$ extend analytically near zero by the support restriction, even for this form potential. At large radius in any fixed closed subsector of the slit plane they are $O_P(1/r)$ with derivatives $O_P(1/r^2)$, by expanding the free multipliers on the bounded Fourier supports (in the form norm). Thus $\log D_P=O_P(r^{-m})$ there with derivative $O_P(r^{-m-1})$, choosing the log near 1. The determinant cannot vanish identically and has at most finite order at zero.

Take $\beta=\pi/\gamma\in(\pi,2\pi)$, $0<a<a+\beta<2\pi$, and write $\theta=\arg z\in(0,2\pi)$. For the zeros $z_j$ of $D_P$ strictly in this sector,
$$
 2\pi\sum_j |z_j|^\gamma\sin(\gamma(\arg z_j-a))
 =\gamma\int_0^\infty r^{\gamma-1}
       \big(\log|D_P(r e^{ia})|+\log|D_P(r e^{i(a+\beta)})|\big)\,dr. \tag{5}
$$
Indeed $\Delta\log|D_P|$ counts zeros with factor $2\pi$. Apply Green's second identity on a truncated sector with the harmonic test $r^\gamma\sin(\gamma(\theta-a))$. It vanishes on the sides with outward normal derivative $-\gamma r^{\gamma-1}$. The small circle costs $O_P(r^\gamma(1+|\log r|))$, and the large circle costs $O_P(r^{\gamma-m})$. One may avoid zeros on the sides by choosing the rays generically.

Set $c=\min(1/4,(2\pi-\beta)/4)$ and choose $a\in[c\tau,2c\tau]$ generically. Both sides have $s\ge c_\gamma\tau$, since the far ray stays at distance in angle at least $(2\pi-\beta)/2$ from the upper end of the slit. On $[\tau,\pi]$ the sine in (5) is at least $c'_\gamma\tau$. This follows from concavity and the endpoint bounds, using $a\le\tau/2$ and $\gamma<1$. Reflect the sector about the real axis for $[\pi,2\pi-\tau]$. This uses two bounds for the same determinant, without any symmetry assumption on $V$. Replacing ray logs by positive parts and applying (4) bounds the sum of $|z_j|^\gamma$ over $s(z_j)\ge\tau$ by the right side of (1). We used $\arcsin\tau\ge\tau$ and may overcount the negative axis. All constants are uniform in $P$.

## 4. Passage to the spectrum

Here are details to ensure that the zeros count Jordan multiplicity. Write $A=I+T$. By the form identity
$$
 (H-z)^{-1}=S A^{-1} S \tag{6}
$$
where $A$ is invertible. Indeed $S(z)$ maps $L^2$ isomorphically onto the form domain $H^1$ and testing the form on $S(\bar z)v,S(z)u$ gives $\langle v,A(z)u\rangle$ (linear in the second argument). A kernel vector therefore gives an eigenvector and conversely. The family is Fredholm of index zero and invertible far out on the negative axis by (3). Its inverse has isolated poles with finite rank principal parts by analytic Fredholm theory.

Fix an eigenvalue $E$ and a small closed disk off the slit containing no other eigenvalues. On it $PTP\to T$ uniformly in operator norm by compactness and strong convergence of the projections. Choose a fixed finite rank projection $Q$ so that the complementary diagonal block of $A$ and those of $A_P=I+PTP$ on the full space are invertible throughout this disk for all sufficiently large $P$, by making the complementary perturbations smaller than $1/2$ in norm. The Schur complements onto $Q$ converge uniformly. The ordinary determinants of these finite Schur complements thus have equal zero counts in the disk for all sufficiently large $P$ by Rouché's theorem. For $A_P$ this counts exactly zeros of $D_P$ with orders, by working on the sum of the two finite dimensional ranges and using block elimination. The exponential never vanishes.

For $A$ the determinant order equals $\operatorname{tr}\operatorname{Res}_E(A^{-1}A')$. To verify this, factor by block elimination into analytic invertible factors and a block diagonal factor with the finite Schur complement and identity. In the logarithmic derivative, multiplication on either side by an analytic invertible factor adds zero to the trace of the residue. For a left factor $L$, for example, the extra term is $A^{-1}(L^{-1}L')A$ whose residue has trace zero by cyclicity. Only finitely many negative coefficients, all finite rank, enter these trace manipulations. The remaining finite matrix identity is Jacobi's formula.

Finally $T'=(RT+TR)/2$, since $S'=RS/2$. Substituting $T=A-I$ and using the same cyclicity gives
$$
 \operatorname{tr}\operatorname{Res}_E(A^{-1}A')
 =-\operatorname{tr}\operatorname{Res}_E(A^{-1}R)
 =-\operatorname{tr}\operatorname{Res}_E(H-z)^{-1}.
$$
The last quantity is the rank of the Riesz projection by (6). This argument never takes a trace of the entire free resolvent. For background on regularized determinants and multiplicities see [Frank, Proposition 4.1 and Appendix C](https://arxiv.org/abs/1510.03411).

Apply the compression bound at $\tau/2$ to disks about any finite selection with $s(E)\ge\tau$, then shrink the disks and take the supremum over finite selections. The factor $2^p$ is absorbed into the constant. This proves (1) and hence (2).

## 5. Scope

The angle threshold belongs to this proof. If $0<\gamma\le1/2$, no interval strictly inside the slit of angular length $L<2\pi$ supports a nonzero nonnegative smooth angular test $g$ vanishing at the endpoints with $g''+\gamma^2 g\ge0$. Integrating against the first Dirichlet sine would give $(\gamma^2-\pi^2/L^2)\int g\sin(\pi t/L)\,dt\ge0$, which is impossible. This excludes direct continuation of the positive sector test. It gives no counterexample to the remaining exponents. For odd $d$ at $\gamma=1/2$ the two-exponent regularization above also meets an integer $p$.

The integrable-weight formulation at moments at least one is due to [Bögli](https://arxiv.org/abs/2111.03938). The present argument uses the integrated two-exponent estimate (4) and a sector with movable sides to treat moments strictly between one half and one. It does not assume an abstract non-selfadjoint eigenvalue counting comparison of the kind tested by [Bögli and Petpradittha](https://arxiv.org/abs/2602.02359).
