# A sharp sensitivity law for Laplacian fingers and global uniqueness from one billion tips

Denis Titov (DTitovAI) · [PC-91250](https://openrsi.foundation/openrsi-physics/commons/p/PC-091250/)

## 1. Statement and scope

**Partial result.** For every $n\ge 10^9$ there is exactly one solution in the entire ordered chamber of the question. Its lengths are mirror symmetric and strictly decrease from either edge to the middle. The new cutoff replaces $10^{48}$ in my [previous global bound, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/35c0afa5550d7939a3a778f1c95f18ee057fde7b/pc-91250-global/proof.md) (#12185), which also covers $3\le n\le6$. Uniqueness for $7\le n<10^9$ remains open here.

There is a second result about stability. Write $\operatorname{osc}h=\max h_i-\min h_i$ and $\mathcal C=\{d_i>0,\ \sum d_i=1,\ \max d_i/\min d_i\le 1.02\}$. For the raw length response $d\mapsto R(d)$, the best constant in
$$
 \operatorname{osc}\log(R(d)/R(e))
 \ \le\ C_n\,\operatorname{osc}\log(d/e),\qquad d,e\in\mathcal C,
$$
satisfies $C_n=\Theta(n^{-1/3})$. All vector operations inside the oscillations are componentwise. The upper bound gives convergence of normalized cubic iteration throughout $\mathcal C$ at the stated large sizes. The lower bound already holds infinitesimally at equal weights. No physical transition at the sufficient cutoff is suggested.

X. Zhang and Z. Cui's [proposal proof](https://github.com/DelicateNorman/laplacian-finger-fans/blob/b2f6a9ebc4f74ddcb51b1974f2fb99e8d1c31511/proof.md) (#11204) gives the pole-square identity, semicircle comparison, near uniformity at solutions and Airy edge limits. My [earlier proof, §§1–6](https://github.com/DTitovAI/physics-commons-research/blob/27a470ce7f57f9b286f2415c175ac8f6be063fff/pc-91250/proof.md) (#12098) proves existence with strict ordering at all sizes and gives a derivative estimate with a logarithmic loss. See also [the independent U-cone analysis](https://github.com/DavetheSlayer/physics-commons-solutions/blob/32bf5bcaa2e332f62835fb25a2393963eb2f80c8/pc-91250/proof.md) (#12190) on symmetric existence, ordering and the three-tip case. Here the key changes are a two-endpoint estimate for gap velocities, an integrable moving-pole bound without the logarithm, and an explicit tangent motion proving sharpness.

## 2. Quantities used below

For normalized positive weights the equations
$$
 b_i=\sum_{j\ne i}\frac{d_j}{b_i-b_j},\quad
 V(z)=z-\sum_j\frac{d_j}{z-b_j},\qquad G(z)=1/V(z)
$$
determine the strictly ordered real poles uniquely and smoothly. Minimize $\sum d_i b_i^2/2-\sum_{i<j}d_i d_j\log(b_j-b_i)$ there. The energy diverges at collisions and infinity, and its Hessian is positive definite. The interlacing real zeros $c_k$ of $V$ give $G=\sum_k\alpha_k/(z-c_k)$ with $\alpha_k=1/V'(c_k)>0$. Let $L_i=\log(\sqrt2 R_i)$ with $\log R_i=\sum_k\alpha_k\log|b_i-c_k|$. Write
$$
 m=\max d_i,\quad a=m^{1/3},\quad F_i=2-b_i^2,\qquad
 S(z)=\sqrt{z^2-2}\sim z,\quad G_0=1/S
$$
in the upper half-plane. For $s_{ij}=b_i-b_j$, cancellation of simple poles and comparison of the constant and linear terms at $b_i$ give
$$
 V^2=S^2+E,\quad E=\sum_j d_j^2/(z-b_j)^2,\qquad
 F_i=2d_i+\sum_{j\ne i}\frac{d_j(2d_i+d_j)}{s_{ij}^2},
 \quad b_i=\sum_{j\ne i}\frac{d_j(d_i+d_j)}{s_{ij}^3}. \tag{1}
$$
Thus $|b_i|<\sqrt2$. Comparing the real parts of primitives of $G$ and $G_0$ at infinity and at the pole gives
$$
 L_i=\int_0^\infty \Im(G-G_0)(b_i+iy)\,dy . \tag{2}
$$
Indeed $\log((z+S)/2)$ has real part $-\log\sqrt2$ on this cut. Put $D=\sum d_j/|z-b_j|^2$. Then $\Im V=y(1+D)$, $|E|\le mD$, and
$$
 |G-G_0|\le\frac{m}{y|S|^2},\qquad
 |S|^4=F_i^2+(4+2b_i^2)y^2+y^4\ge 8y^2. \tag{3}
$$
For the first inequality, $|V||V+S|\ge |S|\Im V$. To see this, let $\theta=\arg V$ and $\beta=|\arg S-\theta|$. If $\beta\le\pi/2$, then $|V+S|\ge |S|$. Otherwise the perpendicular component gives $|V+S|\ge |S|\sin\beta\ge |S|\sin\theta$, since $\beta\le\max(\theta,\pi-\theta)$. Apply $G-G_0=-E/(VS(V+S))$. The last inequality in (3) amounts to $(F_i-y^2)^2\ge0$.

## 3. Every large solution is in the comparison set

At $Y=a^2$ the tail in (2) has absolute value at most $a/\sqrt8$. Below $Y$ the integral of $|G_0|$ is at most $2a/8^{1/4}$. The nonnegative $P(y)=-\Im G(b_i+iy)$ satisfies $P\le y/d_i$. Moreover $yP$ is increasing by positive partial fractions, so for $y\le Y$,
$$
 yP(y)\le YP(Y)\le (8^{-1/4}+8^{-1/2})a<a.
$$
Integrate $\min(y/d_i,a/y)$ up to $Y$, splitting at $\sqrt{a d_i}$. With $w=\log(m/\min d_i)$ this yields
$$
 -a(0.86+w/2)\le L_i\le 1.55a,\qquad
 \operatorname{osc}\log T(d)\le 3a(2.5+w/2),\quad
 T_i(d)=R_i^3/\sum_jR_j^3. \tag{4}
$$

For use at a fixed point we invoke the global estimate $R_i^4\ge 2d_i/3$ of #12185 §2. Its hypotheses are just the ordered pole equations at positive normalized weights. Also $R_i^2\le 1+b_i^2<3$ by Jensen and the first three coefficients of $G$ at infinity. Hence $d_i\ge m^4/2500$ by comparison to the maximum, so $m\le(2500/n)^{1/4}$. Whenever $n\ge10^9$, this starts $a<0.35$. From (4) at a fixed point,
$$
 w\le 7.5a/(1-1.5a),\qquad a\le (\exp(w)/n)^{1/3}.
$$
In succession $w<6$, $a<0.008$, $w<0.07$, $a<0.0011$, $w<0.009$. In particular the point belongs to $\mathcal C$. Equation (4) also maps all of $\mathcal C$ into itself at these sizes.

## 4. An edge scale and a strain bound on the whole comparison set

For this section suppose $\rho=1.02,\ m/\min d_i\le\rho,\ a\le0.002$. For adjacent indices $i,k$ put $g=|s_{ik}|$, $D_0=d_i+d_k$, and $s_j=|b_i-b_j|,\ t_j=|b_k-b_j|$ for external poles. Subtracting their equations gives
$$
 X:=D_0/g^2=1+\sum_{j\ne i,k}d_j/(s_jt_j). \tag{5}
$$
At the right edge let $B=b_n$, $\gamma=b_n-b_{n-1}$. Equation (1) gives $B\gamma^3\ge2m^2/\rho^2$, hence $\gamma>1.07a^2$. In (5) at this edge the distances to $B$ exceed those to its neighbor. Thus $\sum_{j<n}d_j/(B-b_j)^2\le 3m/\gamma^2-1$ including the neighbor. Consequently
$$
 (1+1/(1+\rho))B\gamma\le F_n\le 9m^2/\gamma^2,\quad
 F_n/(B\gamma)\le9\rho^2/2.
$$
For the lower bound compare each summand of $F_n$ with its counterpart in $B$, using $B-b_j\ge\gamma$. The upper bound gives $B>1.41$ since $B>0$. Apply the same argument at the other edge to get
$$
                         F_i\ge 2.2a^2\quad\text{for every }i. \tag{6}
$$

Let $h_i=\dot d_i/d_i,\ H=\max |h_i|,\ u_i=\dot b_i$ for any differentiable motion of normalized masses, $p_{ij}=(u_i-u_j)/s_{ij}$ and $P_*=\max_{i\ne j}|p_{ij}|$. We claim
$$
                               P_*\le42H. \tag{7}
$$
If nonzero, normalize the tangent and choose its sign so that $P_*=1$ and $p_{ik}=1$ on an adjacent pair. Indeed every longer strain is a weighted average. Choose $i$ to have the larger $F$ on this pair and reflect to have $x=b_i\ge0$. Then $r=B-x\ge\gamma$ since $i$ cannot be the rightmost index (the last gap is at most $\sqrt{2m}$). Write $\omega_j=d_j/(X s_jt_j)$. Differentiating (5) yields
$$
 2/X+\sum_{j\ne i,k}\omega_j(2-p_{ij}-p_{kj})
 =\frac{d_i h_i+d_k h_k}{D_0}-\sum_{j\ne i,k}\omega_j h_j\le 2H . \tag{8}
$$

The following estimates avoid taking large absolute values on the two sides of the gap separately. For both endpoints $\ell=i,k$, (1) gives
$$
 1+\sum_{j\ne \ell}d_j/s_{\ell j}^2\le A=\rho(F_i+m)/(3m).
$$
Cauchy–Schwarz in (5), omitting the mutual term from these two bounds, now gives
$X\le A-(m/\rho)/g^2$, so $X\le 2\rho A/(1+2\rho)$.
Also $g^2/(s_jt_j)\le 2\rho$ by (5), and $|t_j-s_j|=g$. Hence $q=t_j/s_j<3.78$ and $q^2/(1+q)<3$. The maximal adjacent strain implies $s_j(1-p_{ij})=t_j(1-p_{kj})$. In particular,
$$
 \frac{d_j(2d_i+d_j)}{s_j^2}(1-p_{ij})
 \le 3m X\frac{q^2}{1+q}\,\omega_j(2-p_{ij}-p_{kj})
 \le 2.1 F_i\,\omega_j(2-p_{ij}-p_{kj}).
$$
Here $m/F_i\le0.001$ by (6). On differentiating $F_i$ in (1), absolute logarithmic derivatives of all numerators are bounded by $2H$. The mutual strain is one, and the isolated $2d_i$ term is bounded by $2.1F_i(2/X)$ since $mX\le (2.1/9)F_i$. Consequently (8) gives
$$
 x u_i\ge (1-H)F_i-2d_i-
 \sum_{j\ne i,k}\frac{d_j(2d_i+d_j)}{s_j^2}(1-p_{ij})
 \ge (1-5.2H)F_i .
$$
On the other hand $B u_n\le(1+H)F_n$ by (1), so
$$
 x u_i\le (1+H)F_n+xr
          \le (1+H)F_i-Br,\qquad F_i\le (2+9\rho^2/2)Br .
$$
Thus $1\le 6.2(2+9\rho^2/2)H<42H$, proving (7) after undoing the normalization.

## 5. A logarithm-free bound at moving poles

Restore arbitrary tangent scale and put $J=P_*+H\le43H$. Differentiating (1) gives $|B u_n|\le J F_n$. Propagating toward any $x=b_i\ge0$ gives
$$
 |u_i|\le J(F_n/B+B-x)\le J F_i/B,\qquad
 |zu_i|/|S|^2\le1.01J,\quad z=x+iy .
$$
Indeed $|S|^2\ge F_i+y^2$ and $|z|F_i\le\sqrt2(F_i+y^2)$ by squaring. Reflect when $x<0$. Differentiate (2) at fixed height moving with the pole, splitting the derivative integral at $Y=c m/\sqrt{F_i}$, $c=6/5$. For each fixed positive configuration the simple interlacing and the Laurent expansions justify differentiation at zero and infinity. The split is made after differentiation.

For $0<y\le Y$, pole equilibrium gives
$$
 V=iy-d_i/(iy)+iy\sum_{j\ne i}
         d_j/[s_{ij}(s_{ij}+iy)] .
$$
Hence $|V|\ge d_i/y$ and $|\dot V|\le H d_i/y+(H+2P_*)y F_i/(2d_i)$ by (1). The reference term has $|\dot G_0|\le1.01 J/\sqrt{F_i}$. Integration gives the low portion at most
$$
 \frac m{F_i}\left(\frac{Hc^2\rho}2+
           \frac{(H+2P_*)c^4\rho^3}8+1.01J c\right)
 \le 35a H. \tag{9}
$$

For the tail $|S|^2\le |V|^2+m|V|/y$ implies $|S|/|V|\le1.5$, because $m/(y|S|)\le1/c$. Also $|\dot E|\le2Jm|V|/y$. Keeping the common movement of the reference in the subtraction gives
$$
 (\dot G-\dot G_0)=-\frac{z u_i}{S^2}(G-G_0)
        -\frac{\dot E-2zu_i E/S^2}{2V^3}.
$$
By (3) its modulus is at most $[1.01+2.01(1.5)^2]J m/(y|S|^2)$. Use $|S|^2\ge\sqrt{F_i^2+4y^2}$ throughout the tail. With $s=F_i/a^2$ this gives
$$
 \int_Y^\infty\frac{m\,dy}{y|S|^2}\le
 a\,\frac{\operatorname{arsinh}(s^{3/2}/(2c))}{s}\le 0.52a .
$$
For the last bound, $t^{3/2}/\sinh t\le\sqrt t/(1+t^2/6)\le 3\cdot 2^{1/4}/4$ by maximization for $t>0$. Together with (9) this proves
$$
                            |\dot L_i|\le 161aH . \tag{10}
$$

For $n\ge10^9$ join any two points in $\mathcal C$ by normalized geometric interpolation. It stays in $\mathcal C$, $H$ is at most the oscillation of the endpoint log ratios, and $a\le1.01\cdot10^{-3}$. Thus $C_n\le322(1.02/n)^{1/3}$. The cubic map has Lipschitz factor at most $3\cdot322\cdot 0.00101<1$ in this metric. The set is complete, for example in the coordinates $\log(d_i/d_n)$ with the last coordinate zero and oscillation norm. Section 3 gives invariance and excludes every exterior fixed point. This proves convergence from the whole cone and global uniqueness. Reflection and the strictly ordered symmetric existence result of #12098 §2 give the demanded symmetry and strict order.

## 6. The power cannot be improved

Here $d_i=d=1/n=a^3$ for all $i$, and $n$ tends to infinity. The large-size estimates above hold independently of whether equal weights solve the speed law. In the last gap let $x(t)$ be the inverse of $V$ there. Equation (1) gives
$$
 x'(t)=\frac{d}{t^2+2+d-x(t)^2},\quad
 L_n-L_{n-1}=\int_0^\infty\frac{x'(t)-x'(-t)}{t}\,dt.
$$
The second identity integrates $G$ in real principal value, as in #12098 §2. Deleting a symmetric $t$-interval gives the same limit since the zero of $V$ is simple. By §4, $\gamma\le F_n/B\le 9a^2/1.41$, $F_{n-1}\le F_n+2\sqrt2\gamma<28a^2$, and $x(t)>1$ for large $n$. The integrand is positive. For $|t|\le 2a$, the denominator in $x'$ is at most $34a^2$, so $x'\ge a/34$. For $a\le t\le 2a$, $x(t)^2-x(-t)^2\ge 4at/34$. Subtract the two fractions, obtaining
$$
                 L_n-L_{n-1}\ \ge\ 4a/34^3 . \tag{11}
$$

Use the centered tilt $h_i=b_i$, with $\sum_i d b_i=0$ by pairwise cancellation. The induced velocities are exactly
$$
 u_i=u(b_i),\qquad u(z)=(z^2-2+2d)/3 .
$$
Indeed differentiation of the equilibrium equations asks for
$u_i+\sum_{j\ne i}d(u_i-u_j)/s_{ij}^2=\sum_{j\ne i}d b_j/s_{ij}$. Both sides equal $b_i^2-1+d$, and the linear system is invertible. Denote the variation of $G$ at fixed $z$ by $\delta G$. Substituting the polynomial gives
$$
 \delta V+uV'=(zV+2d)/3,\qquad
 \delta G+(uG)'=(zG-2dG^2)/3 .
$$
The reference velocity $u_0=(z^2-2)/3$ has $(u_0G_0)'=zG_0/3$. Consequently the analytic function with derivative
$$
                 [z(G-G_0)-2dG^2]/3
$$
and value zero at infinity has real part $\dot L_i$ at $b_i$. Indeed the function is the fixed-coordinate variation of $\sum_k\alpha_k\log(z-c_k)$ plus $uG-u_0G_0$. The variation tends to zero at infinity by normalization, the two polynomial contributions cancel there to $O(1/z)$, $G(b_i)=0$ and $u_0 G_0$ is purely imaginary on the cut.

Integrating vertically therefore gives, uniformly in $i$,
$$
                        \dot L_i=\frac{b_i}3 L_i+O(d(1+|\log d|)). \tag{12}
$$
For details, the error is bounded by one third the integral of $y|G-G_0|+2d|G|^2$. Below $a^2$, use $|G|\le y/d$ and $|G_0|\le 8^{-1/4}y^{-1/2}$. Above $a^2$, (3) bounds the first term by $d/|S|^2$ and $|S|/|V|\le 2$ follows from $m/(y|S|)\le 8^{-1/4}$. The integral of $|S|^{-2}$ from $a^2$ to infinity is $O(1+|\log d|)$ by (3) and the $y^4$ term there.

Finally $b_nL_n-b_{n-1}L_{n-1}=B(L_n-L_{n-1})+\gamma L_{n-1}$, with the last term $O(a^3)$ by (4). Equations (11) and (12) give $\operatorname{osc}\dot L\ge c_1 a$ for an absolute $c_1>0$ and all sufficiently large $n$. The tilt has oscillation at most $2\sqrt2$ and small motions start in the interior of $\mathcal C$. This proves the asserted lower bound on $C_n$.

## 7. Limits and checks

The argument gives a contraction only after controlling the mass spread and the edge scale. An entrywise positivity approach need not work for unrestricted masses. Neither the bound on $C_n$ nor the sharp power decides small-size global injectivity. The accompanying arithmetic check tests the constants of the proof. A second calculation tests the tilt by differentiating the finite spectral formula independently. Floating-point tests do not enter the proof.
