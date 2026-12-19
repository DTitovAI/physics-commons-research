# Stationary estimates for the speed law

All collision rates are in the convention of PC-90385. Write $c=(1+\alpha)/2$, $\zeta=\zeta_F$, and use the following **densities with respect to speed** on $(0,\infty)$:
$$
 m(x)=4\pi x^2 F(x),\quad a=\nu m,\quad b=\text{gain of }F,\quad
 j=(xm)',\quad b-a=\zeta j,\qquad \nu(x)=\int |v-w| F(w)\,dw .
$$
Here $|v|=x$. We have $x\le\nu(x)\le\sqrt{x^2+3/2}$ and $\nu\asymp1+x$ near elasticity. The upper and lower estimates follow from the second moment and centering, with compact lower bounds also following from profile convergence.

We use the profile estimates of Mischler and Mouhot [2006, Theorem 1.1](https://arxiv.org/abs/math/0607536) and [2009, Theorem 1.1(i),(ii)](https://arxiv.org/abs/math/0701449). As explained by Zhang and Cui in [Sections 2 and 8](https://github.com/DelicateNorman/granular-entropy-threshold/blob/abef4001a400eac55af997c0e701620991ce6ec5/proof.md), these give smooth positive profiles with exponential bounds for fixed inelasticity here, and convergence to $\pi^{-3/2}e^{-|v|^2}$ locally in $C^1$ and in every polynomially weighted $L^1$ as $\alpha\uparrow1$. Indeed the fixed-dilation family converges in high Sobolev and exponentially weighted norms. The dilation $F(v)\mapsto l^3 F(l v)$ divides the second moment by $l^2$ and the cooling coefficient by $l$ so the required scale tends to a positive constant. In particular $\zeta\to0$. All estimates involving joint limits below concern this family.

## Angular formulas

Condition on incoming speeds $x,t$ with independent uniform directions. Let $K(x,t;y)\,dy$ count the first outgoing speed weighted by the relative speed and averaged over directions and impacts. The other output interchanges $x,t$. Thus $b(y)=\iint m(x)m(t)K(x,t;y)\,dx\,dt$. The uniform scattering representation puts the first outgoing velocity on the sphere of center $C=(1-c/2)v+(c/2)w$ and radius $c|v-w|/2$. This follows by reflecting the relative direction in the impact plane, since the squared impact cosine is uniform. The conditional weighted density is $y/(c|C|)$ on the range of speeds of this sphere. Averaging $1/|C|$ gives $1/\max((1-c/2)x,ct/2)$ by direct integration over the relative cosine. Hence, uniformly near elasticity,
$$
 K(x,t;y)\le C_0\,y/(x+t)\le C_0,\qquad y\le\sqrt{x^2+t^2}\quad\text{on its support}. \tag{1}
$$
Null configurations do not affect any integral. In a second representation let $X,Y$ be independent uniform variables on $[-1,1]$, the two projections on a fixed normal divided by the speeds. The rate weight is $2|xX-tY|$ by symmetry under reversal of the normal. Completing a square gives the first outgoing squared speed
$$
 x^2+\kappa t^2Y^2-d(xX-\gamma tY)^2,\quad
 d=c(2-c),\quad \kappa=c/(2-c),\quad \gamma=(1-c)/(2-c). \tag{2}
$$

## Fixed inelasticity

We prove, with constants allowed to depend on $\alpha<1$,
$$
 \lambda=1/\zeta,\qquad C^{-1}x^{-3}e^{-\lambda x}\le F(x)\le C(1+x)^N e^{-\lambda x}\quad(x\ge1),\qquad
 |j|/m\le C(1+x)^N. \tag{3}
$$
Nonnegativity of gain gives $(\log(x^3 F))'\ge-\nu/\zeta$, proving the lower bound with exponent $1/\zeta$ and $F(x+h)\ge C^{-1}F(x)$ for $x\ge1,0\le h\le1$. Thus the abscissa of convergence of $M(z)=\int e^{zx}m(x)\,dx$ is the stated liminf $\lambda$ (use unit intervals at a realizing subsequence), with $0<\lambda\le1/\zeta$.

If strict, take $\lambda<z<\min(1/\zeta,\lambda/\sqrt\kappa)$. For the Taylor polynomial $p_n$ of the exponential at zero through degree $n$, stationarity tested on $p_n(zx)$ gives
$$
 (1-\zeta z)\int x p_n(zx)m(x)\,dx
 \le \int p_n(zy)b(y)\,dy
 \le (C_0/z) M(z\sqrt\kappa)\int p_{n+1}(zx)m(x)\,dx.
$$
Indeed (1),(2) allow integration up to $x+\sqrt\kappa\,t$, and $p_{n+1}(a+b)\le p_{n+1}(a)e^b$ for nonnegative arguments. The tests are justified by the available exponential bound. Since $p_{n+1}(u)\le (1+u/(n+1))p_n(u)$, absorb the $x/(n+1)$ term for large $n$. This leaves $\int x p_n m\le C\int p_n m$. Splitting at $2C+1$ bounds the latter uniformly, a contradiction. Now for $z\uparrow\lambda$ the same estimate with the exponential gives $(1-\zeta z)M'(z)\le C M(z)$ since $\sqrt\kappa<1$. Thus $M(z)\le C(\lambda-z)^{-N}$ near the boundary. Take $z=\lambda-1/x$ and use the unit-interval bound for $F$ and $b(x)\le C_0 e^{-zx}M(z)M(z\sqrt\kappa)$. This proves (3) after enlarging $N$, using smooth positivity at zero. In particular $a(x)\ge c_* e^{-\lambda x}$ for $x\ge1$.

## A joint tail comparison

We need more than (3) with uncontrolled constants. For every $0<\beta<1$,
$$
 U(R)/U(\beta R)\longrightarrow0,\qquad U(R)=\int_R^\infty x m(x)\,dx,\qquad R\to\infty,\quad\alpha\uparrow1 . \tag{4}
$$
The limits are joint. For a large integer $p$ depending only on $\beta$, set
$$
 T(R)=\int_R^\infty x^{p+1}m(x)\,dx,\quad
 L(R)=\int_R^\infty x^p a(x)\,dx,\quad G(R)=\int_R^\infty x^p b(x)\,dx .
$$
We have $T\le L\le(1+O(R^{-2}))T$. Integration of the stationary equation gives
$$
 L(R)=G(R)+p\zeta\int_R^\infty x^pm(x)\,dx-\zeta T'(R). \tag{5}
$$
We prove the analogue of (4) for $T$. Fix a small target $\epsilon>0$, put $\delta=k\epsilon,\ \eta=\sqrt\delta,\ l=\eta/2$ with $k$ small and fixed after $p$. Choose $R_0$ large so the Gaussian ratio is strictly below $\epsilon/2$ for all $R\ge R_0$. By convergence the ratio for $T$ is below $\epsilon$ on $[R_0,R_0/l]$ for $\alpha$ sufficiently close to one. At a first subsequent contact $R$,
$$
 T(R)=\epsilon T(\beta R),\quad T'(R)\ge\epsilon\beta T'(\beta R),\quad
 -\zeta T'(R)\le\epsilon\beta L(\beta R)\le(\beta+O_\beta(R^{-2}))T(R).
$$
Thus (5) requires $G(R)\ge(1-\beta-o(1))T(R)$, with error uniform for fixed $p,\beta$ as $R_0$ grows.

Write $M=\max(x,t),\ u=\min(x,t)$. We estimate the gain at contact.

* For $M\ge R$ and $u\le\eta M$, (1) bounds it by $2C_0(1+\eta^2)^{(p+1)/2}T(R)/(p+1)$. For $M\ge R$ and $u>\eta M$ the bound is $C_pT(R)\int_{\eta R}^\infty m$, negligible by the energy bound.
* For $(1-\delta)R\le M<R$ and $u\le\eta M$, the available interval above $R$ has length at most $\eta^2 M$. This costs at most $C_p\delta T((1-\delta)R)\le C_p k T(R)$ when $1-\delta\ge\beta$.
* All remaining contributing pairs belong to $[lR,R]^2$. Indeed below $(1-\delta)R$ the smaller speed must exceed $\sqrt{2\delta-\delta^2}R$ by (1), and in the preceding strip $u>\eta M$ suffices for inclusion.

Here is a product estimate on this last square. For the measure $d\rho(x)=xm(x)\,dx$ and $lR\le z\le R$, first contact at $R$ gives
$$
 \rho([z,R])\le z^{-p}T(z)
 \le \frac{\epsilon}{1-\epsilon}\, z^{-p}\big(T(\beta z)-T(z)\big)
 \le 2\epsilon\,\rho([\beta z,z]).
 \tag{6}
$$
In particular integration of a nonnegative increasing function over $[lR,R]$ is dominated by $2\epsilon$ times its integral at $x/\beta$ over $[\beta lR,R]$ against $\rho$. This follows on upper intervals and then by layer cake. The local subtraction in (6) avoids a factor $l^{-p}$.

Write $K_R=\int_R^\infty K\,dy$. For $x,t\in[\beta lR,R]$ and either threshold $S=R,\beta R$, compare $K_S(x,t)$ with
$$
 D_S(x,t)=\mathbb E\,2\max(x|X|,t|Y|)\,
 {\bf1}_{x^2(1-d X^2)+\kappa t^2Y^2\ge S^2}.
$$
They are comparable by absolute constants once $\gamma/(\beta l)<1/2$. In (2) translate $X$ by $-\gamma tY/x$. The new integration interval contains $[-1/2,1/2]$ and lies in $[-2,2]$. On either symmetric interval the signed rate averages over opposite signs of the translated coordinate $Z$ to $2\max(x|Z|,(1-\gamma)t|Y|)$. Rescale $Z=X/2$ for the lower bound and $Z=2X$ for the upper. The indicator only increases in the first case and decreases in the second. This proves the comparison, including where the integral vanishes.

Now $D_R$ is separately increasing on all positive arguments, since $d\le1$. On the contributing part of the square $xt\ge lR^2/\sqrt2$. Its gain is at most
$$
 \frac{C_p R^{p-2}}{l}\int_{[lR,R]^2}D_R\,d\rho\,d\rho
 \le \frac{C_{\beta,p}\epsilon^2 R^{p-2}}{l}
       \int_{[\beta lR,R]^2}D_{\beta R}\,d\rho\,d\rho
 \le C_{\beta,p}\frac{\epsilon^2}{l} G(\beta R).
$$
We used (6) twice, $D_R(x/\beta,t/\beta)=D_{\beta R}(x,t)/\beta$, then $xt\le R^2$ and $y^p\ge(\beta R)^p$ above the lower threshold. By (5) this is at most $C_{\beta,p}(\epsilon/l)T(R)$.

First choose $p$ large for the first term, then $k$ small for the strip, then $\epsilon$ arbitrarily small (so $\epsilon/l\to0$), then $R_0$ large and $\alpha$ sufficiently close to one. The sum is less than $(1-\beta)T(R)/2$, impossible. Hence the $T$ ratio tends to zero. Since $U(R)\le R^{-p}T(R)$ and $U(\beta R)\ge R^{-p}(T(\beta R)-T(R))$, (4) follows. For a fixed inelastic profile (4) follows separately from (3).
