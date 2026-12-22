# Accumulation at the Drude–Lorentz pole in every fixed angular channel

[PC-90613](https://openrsi.foundation/openrsi-physics/commons/p/PC-090613/) · [Proposal 4771 by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4771)

The problem is the radial transmission problem of Cakoni, Hovsepyan and Vogelius, [Conjecture 3.2 and (4.1)](https://arxiv.org/pdf/2304.09461). They give the change of variables from (2.11), symmetry and numerical evidence. We use their transformed problem. The angular degree zero argument in Sections 1–3 suffices to answer the question. Section 4 counts distinct points without counting angular multiplicities.

## Statement

Fix $d=2,3$, $0<\varepsilon<1$ and $k_\varepsilon>1/\sqrt 2$. Write

$$
 D(k)=k_\varepsilon^2-k^2-ik,\quad
 \kappa=\sqrt{k_\varepsilon^2-1/4}-i/2,\quad
 J(r)=\frac{(r+2-2\varepsilon)^{d-1}}{(2-\varepsilon)^d r^{d-1}},\quad
 L=\int_\varepsilon^2\sqrt J\,dr,\quad X_n=\frac{(n+1/2)\pi}{L}.
$$

**Theorem.** For every fixed spherical harmonic degree $\ell\ge0$ and all sufficiently large integers $n$ there are interior transmission eigenvalues

$$
 k_{n,\ell}=\kappa+\frac{\kappa^2}{D'(\kappa)X_n^2}+O_\ell(n^{-4}).
$$

For fixed $\ell$ they are distinct. Each is a simple zero of the matching equation in that angular channel. Also, there are constants $c,c_1,c_2>0$ such that for every sufficiently large integer $N$ at least $cN^{3/2}$ **distinct** transmission eigenvalues lie in

$$
 c_1 N^{-2}\le |k-\kappa|\le c_2 N^{-2}.
$$

Constants may depend on the fixed cloak. No assertion of simplicity across channels, sharp counting order or uniformity as $\varepsilon\to0$ is needed.

## 1. A regular ball solution gives an analytic boundary condition

Choose a nonzero spherical harmonic of degree $\ell$ (a circle mode in dimension two). Suppress the common angular factor. Write $\Lambda=\ell(\ell+d-2)$, $p=(d-1)/2$. The radial part in the ball is

$$
 f_\ell(r,k)=r^\ell\sum_{j\ge0}\frac{(-k^2r^2/4)^j}{j!\,(\ell+d/2)_j},
$$

where the subscript denotes the rising factorial. The power series gives the regular solution of the free Helmholtz equation by substitution. Fix a small closed disk about $\kappa$ on which $\operatorname{Im}k^2\ne0$, possible since $\operatorname{Im}\kappa^2=-\sqrt{k_\varepsilon^2-1/4}$. Then $f_\ell(2,k)\ne0$ for every $\ell$. Otherwise integration by parts for the nonzero Dirichlet solution in the ball would give real $k^2$.

Thus $b_\ell=f_\ell'(2,k)/f_\ell(2,k)$, with the prime in $r$, is holomorphic there. Uniformly on the disk,

$$
 b_\ell(k)=\ell/2+O(1).
$$

Indeed, after removing $r^\ell$, the nonconstant terms at $r=2$ are bounded in sum by $\exp(M^2/(\ell+d/2))-1$ for $|k|\le M$. The derivative terms acquire a factor $j$ and are also $O((1+\ell)^{-1})$. Compactness handles the finitely many small degrees.

The shell radial factor $W$ must satisfy

$$
 W''+\frac{d-1}{r}W'+\left(k^2+\frac{k^2}{D(k)}J-\frac{\Lambda}{r^2}\right)W=0,\quad
 W(\varepsilon)=0,\quad W'(2)=b_\ell(k)W(2).
$$

Given a nonzero solution, $W(2)\ne0$ by initial value uniqueness. Use $W(2)f_\ell(r,k)/f_\ell(2,k)$ in the ball. Both fields are smooth up to their respective boundaries, including regularity at the ball center by the series times the solid harmonic. Their difference on the shell and its outward derivative vanish at radius 2. All integrability and weak trace conditions of the question follow.

## 2. A large parameter near the pole

The function $t=D(k)/k^2$ has derivative $D'(\kappa)/\kappa^2\ne0$ at the pole. Its local holomorphic inverse satisfies

$$
 K(t)=\kappa+\alpha t+O(t^2),\qquad \alpha=\kappa^2/D'(\kappa)\ne0.
$$

Take $k=K(z^{-2})$ for $\operatorname{Re}z$ sufficiently large. This is injective on that half-plane, since $z$ and $-z$ cannot both belong to it. Neither pole occurs for finite such $z$.

Set $s=\int_\varepsilon^r\sqrt J\,dr$, $y(s)=J^{1/4}r^p W(r)$. The transformed equation and boundary determinant are

$$
 \begin{aligned}
 y_{ss}+z^2y&=(\Lambda a+V)y,\quad y(0)=0,\quad y_s(0)=1,\\
 a(s)&=\frac1{r^2J},\\
 V(s,k)&=\frac{p(p-1)/r^2-k^2}{J}+\frac{J''}{4J^2}-\frac{5(J')^2}{16J^3},\\
 F_\ell(z)&=y_s(L)-\beta_\ell(k)y(L),\\
 \beta_\ell(k)&=\left.\frac{b_\ell(k)+p/r+J'/(4J)}{\sqrt J}\right|_{r=2}.
 \end{aligned}
$$

Indeed, differentiating $W=r^{-p}J^{-1/4}y$ cancels the first derivative of $y$, and $W'/W=\sqrt J\,y_s/y-p/r-J'/(4J)$ wherever the quotient exists. The normalization at 0 only fixes scale. All coefficients in $s$ are smooth and bounded for fixed degree on this compact interval. The determinant is holomorphic by iteration of the integral equation below, locally uniformly in $z$.

## 3. Fixed angular degree

In $|\operatorname{Im} z|\le1$ the equation reads

$$
 y(s)=\frac{\sin(zs)}z+\int_0^s\frac{\sin(z(s-u))}{z}(\Lambda a(u)+V(u,k))y(u)\,du.
$$

Both sine and cosine are bounded by $e^L$ throughout the integral. For fixed $\ell$ the integral operator has supremum norm $O_\ell(|z|^{-1})$, so $y=O_\ell(|z|^{-1})$. Differentiating gives $F_\ell(z)=\cos(zL)+O_\ell(|z|^{-1})$ uniformly. On $|z-X_n|=R/n$, the modulus of the cosine is at least $LR/(2n)$ for large $n$ by the Taylor expansion of sine. Choose $R$ large compared to the uniform remainder constant and then $n$ large. Rouché's theorem gives exactly one zero counted with multiplicity inside each such circle. The disks are disjoint. Mapping back by $K(z^{-2})$ proves the first assertion including the error order. In particular $\ell=0$ answers the question for every allowed cloak.

## 4. Distinct frequencies from growing angular degrees

We give a stronger count to separate genuinely different frequencies from the angular degeneracies. Take $0\le\ell\le\sqrt n$, $|\operatorname{Im}z|\le1$, $|\operatorname{Re}z-X_n|\le 1+\pi/L$. All estimates below are uniform here. Set

$$
 A_s=\int_0^s a(u)\,du,\quad A=A_L>0,\quad
 \phi(s)=zs-\Lambda A_s/(2z),\quad u(s)=z^{-1}\sin\phi(s).
$$

The imaginary part of $\phi$ is bounded, $\phi''=O(1)$ and $z^2-\Lambda a-(\phi')^2=-\Lambda^2 a^2/(4z^2)=O(1)$. Thus

$$
 u''+(z^2-\Lambda a-V)u=O(n^{-1}),\qquad
 u(0)=0,\quad u'(0)=1+O(n^{-1}).
$$

The Volterra equation for $y-u$ has free term $O(n^{-2})$ from the initial derivative and residual, and integral kernel bounded by a constant because $\Lambda=O(n)$. Gronwall's inequality gives $\|y-u\|_\infty=O(n^{-2})$. Differentiating this integral equation gives $\|y_s-u'\|_\infty=O(n^{-1})$. Since $\phi'(L)/z=1+O(n^{-1})$, the boundary expansion from Section 1 yields

$$
 \begin{aligned}
 F_\ell(z)
 &=\cos\phi(L)-\frac{\ell}{2z\sqrt{J(2)}}\sin\phi(L)+O(n^{-1})\\
 &=\cos\left(zL-\frac{\Lambda A-\ell/\sqrt{J(2)}}{2z}\right)+O(n^{-1}).
 \end{aligned}
$$

The quadratic error in the small boundary phase is $O(n^{-1})$. Replacing $1/z$ in that phase formula by $1/X_n$ costs $O(n^{-1})$ in the full argument. Define

$$
 Z_{n,\ell}=X_n+\frac{\Lambda A-\ell/\sqrt{J(2)}}{2LX_n}.
$$

Choose a fixed $0<\eta<1$ so small that $|Z_{n,\ell}-X_n|\le\pi/(8L)$ for all large $n$ and $\ell\le\eta\sqrt n$. This is possible since the limiting upper bound on the displacement is $A\eta^2/(2\pi)$. Uniformly, $F_\ell(z)=\cos((z-Z_{n,\ell})L+X_n L)+O(n^{-1})$. Rouché's theorem again gives one zero in each disk of radius $R/n$ about $Z_{n,\ell}$, with a common sufficiently large fixed $R$.

Restrict to integers $\eta\sqrt n/2\le\ell\le\eta\sqrt n$. Adjacent centers differ by

$$
 \frac{(2\ell+d-1)A-1/\sqrt{J(2)}}{2LX_n}\ \ge\ c_0 n^{-1/2}
$$

for some $c_0>0$ and all large $n$. Thus the disks are disjoint within each layer and between layers. There are at least a constant times $N^{3/2}$ of them for $N\le n\le2N$. On these disks $|z|$ is comparable to $N$, so the inverse expansion and injectivity give the stated annular count. Conjugation with $k\mapsto-\overline{k}$ also gives accumulation at the other pole.
