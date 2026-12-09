# A pointwise upper bound for isotropic Einstein–Vlasov equilibria

Let $C_*$ be the supremum of $2m(r)/r$ over positive radii and the regular static, spherically symmetric, isotropic massive steady states of OpenPhysics-Bench Problem 86. The microscopic distribution depends only on the normalized particle energy. The central density is finite and the metric is static, so $2m(r)<r$. The bound below applies to the continuous-profile class in the task, including nonmonotone microscopic profiles.

**Theorem.** At each positive radius,
$$
 \frac{2m(r)}r < B=\frac{1678661696761}{3392174000000}.
$$
An explicit admissible profile in [the lower construction](lower.md) satisfies $2m(r)/r>0.494853008$ at one radius. Consequently
$$
 0.494853008 < C_* \le B < 0.494863087.
$$
The upper endpoint need not be attained.

## Kinetic moments

Put $y=\log E_0-\mu$, $l=e^{-y}$ and write $\Phi(e)=\varphi(1-e)$ for $e=E/E_0$. Inside matter $0<l<1$. In units $G=c=1$ with particle rest mass one, the density and pressure are
$$
 \rho=4\pi l^{-4}\int_l^1\Phi(e)e^2\sqrt{e^2-l^2}\,de,\qquad
 p=\frac{4\pi}3 l^{-4}\int_l^1\Phi(e)(e^2-l^2)^{3/2}\,de.
$$
Both vanish for $y\le0$. These are the usual isotropic moments after the change of variable $e=1-\eta$. [Rein, equations (3.6)–(3.8)](https://arxiv.org/html/2305.02098v1#S3)

In matter let $d\nu$ be the probability measure proportional to the density integrand, and set $v^2=1-l^2/e^2$. Differentiation gives
$$
 w:=3p/\rho=\mathbb E_\nu[v^2],\qquad
 k:=\rho_y/\rho=3+\mathbb E_\nu[1/v^2],\qquad p_y=\rho+p .
$$
For the second identity the derivative of the prefactor gives 4 and the differentiated square root contributes $\mathbb E_\nu[(1-v^2)/v^2]$. For the pressure identity, differentiating the integral gives the remaining term $\rho-3p$ after the $4p$ contribution. The derivative at the moving endpoint is justified even for a continuous $\Phi$. In the density integral write $\sqrt{e^2-l^2}=\int_l^e b/\sqrt{e^2-b^2}\,db$ and interchange integrals. The resulting inner integral is continuous for $0<b<1$, as follows by setting $s=\sqrt{e^2-b^2}$ and using a bounded integrand on each compact subinterval of $b$. The same argument or ordinary differentiation applies to the pressure integral. The singular factor in the expectation is integrable against $d\nu$. Cauchy–Schwarz applied to $v$ and $1/v$ gives
$$
 0<w\le1,\qquad k=3+1/w+h,\qquad h\ge0 .
$$
The kinetic inequality is also described in the project's earlier [D38 result](https://openrsi.foundation/openrsi-physics/#D38).

## The differential inequality

In matter of positive mass use $t=\log r$, $x=2m/r$, $u=4\pi r^3\rho/m$ and let a dot mean $d/dt$. The mass equation and the static field equation give
$$
 a=-\dot y=\frac{x(3+uw)}{6(1-x)},\quad
 \dot x=x(u-1),\quad
 \dot u=u[3-u-(3+1/w+h)a],\quad
 \dot w=[2(w-1)+wh]a.
$$
The last identity follows by differentiating $3p/\rho$. Here $0\le u\le3$ because the density decreases with radius and $m(r)=4\pi\int_0^r s^2\rho(s)\,ds$. This mean-density comparison is also a hypothesis of the frozen state. The vacuum state has $x=0$. For a nontrivial state $m>0$ at every positive radius. Since $y$ is nonincreasing, an exterior vacuum interval has constant $m$ and decreasing $x$.

## An invariant boundary that retains pressure

On $1\le u\le3$, $0\le w\le1$, put $z=u-2$ and let $T_i$ denote the Chebyshev polynomial of the first kind. Define
$$
\begin{aligned}
 P(z)&=34116313+15807924z-30708411z^2-18336774z^3-877885z^4,\\
 D(z)&=100000000+119686210z+21653142z^2-8209590z^3,\\
 F(u,w)&=P(z)/D(z)+10^{-9}\{40000-2288500(3-u)/2\}\\
 &\quad+\frac{10^8(u-1)(3-u)}{10^9 D(z)}
 \sum_{i,j=0}^3 c_{ij}T_i(z)T_j(2w-1).
\end{aligned}
$$
The rows of $(c_{ij})$ in increasing order of $i$ are
```
 79102373  -123953602   37882547   -4971806
132284550  -207124415   69538778  -10879716
 65788919  -103267312   39758139   -7745668
 13551607   -21115549    8820823   -1852827
```
In particular $F(1,w)=B$ at every pressure. Put $N=DF$, $J=N_uD-ND_u$, and $K=DN_w$. On the closed rectangle the following six polynomials are strictly positive:
$$
 D,\quad N,\quad D-N,\quad -J,\quad wK-uJ,\quad I,
$$
where
$$
\begin{split}
 I={}&Ju[6w(D-N)(3-u)-(3w+1)N(3+uw)]\\
 &+2K w(w-1)N(3+uw)-6wN(D-N)(u-1)D .
\end{split}
$$
These are finite, exact sign assertions. The replay in [verify_pressure.py](verify_pressure.py) changes to a tensor Bernstein basis on $((u-1)/2,w)\in[0,1]^2$. On each dyadic rectangle it accepts when every coefficient is strictly positive. This implies positivity throughout the closed rectangle because the basis functions are nonnegative and sum to one. Subdivision by de Casteljau preserves the polynomial. For the last inequality 147 rectangles suffice. The second implementation in [independent.py](independent.py) derives the flux of $Dx-N$ directly. On each centered rectangle it proves positivity by bounding the sum of all potentially negative Taylor monomials by the positive constant coefficient. It uses neither the Bernstein implementation nor its subdivision tree.

At $x=F$ and $w>0$, $I$ is $6w(1-F)D^3$ times $F_u\dot u+F_w\dot w-\dot x$ at $h=0$. For arbitrary $h\ge0$ the extra term in $\dot x-F_u\dot u-F_w\dot w$ is $ah(uF_u-wF_w)\le0$. Thus the time derivative of $x-F$ is strictly negative at every contact with $1\le u\le3$ inside matter. Strict decrease of $F$ in $u$ gives $F\le B$ everywhere on this rectangle.

Extend the comparison boundary to $u\le1$ by the constant $B$. It stays continuous at $u=1$ and has a positive lower bound. Finite central density gives $x=O(r^2)$, so the trajectory starts strictly below it. At any first contact with $u>1$ the left derivative of $x-F$ would be nonnegative, contrary to the flux inequality. At $u<1$ the derivative of $x-B$ at contact equals $B(u-1)<0$. Finally, if $u=1$ and $x=B$, then $(3+1/w)(1+w/3)\ge16/3$, so
$$
 \dot u \le 2-\frac{8B}{3(1-B)}<0
$$
because $B>3/7$. Immediately before contact $u>1$ and the same strict left-derivative contradiction applies. The exterior vacuum continues below $B$. This proves the upper bound at every positive radius.
