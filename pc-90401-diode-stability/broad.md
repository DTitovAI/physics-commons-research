# Broad Gaussians

Assume $p\le7/2$ in [interpolation.md](interpolation.md). Thus $B\ge B_*=2.81$. Suppress the common positive factor in $g(t)=e^{-Bt^2}\operatorname{sinc}(\alpha t)$, $0\le\alpha\le\pi/2$. The finite numerical bounds below are also checked in [check.py](check.py).

### Derivatives

Average $e^{-By^2}\cos(wy)$ over $0\le w\le\alpha$. Write $u=By^2$, $z=wy$ inside this average. For the negative third derivative times $y^3 e^u$ the integrand is
$$(8u^3-12u^2-6uz^2)\cos z+(12u^2-6u-z^2)z\sin z.$$
For $3/4\le y\le2$ the average is at least $(8u^3-12u^2)\operatorname{sinc}(\alpha y)\ge0$. Indeed $z^2\le .88u$, $u\ge 2.81(3/4)^2$ and $12u^2-6u-z^2\ge6u$. For $\cos z\ge0$ use $z\cos z\le\sin z$, and for $\cos z<0$ both additional terms have good sign. In particular $-g'''(y)\ge14e^{-B}$ on $[7/8,1]$.

For the fourth derivative times $y^4 e^u$ the integrand is
$$[16u^4-48u^3+12u^2-(24u^2-12u)z^2+z^4]\cos z
 +(32u^3-48u^2-8uz^2)z\sin z.$$
For $1\le y\le2$ the same argument works since $32u^3-48u^2-8uz^2\ge24u^2-12u\ge z^2$. Consequently
$$g^{(4)}(y)\ge B^4 y^4 e^{-By^2}(16-48/u+12/u^2)\operatorname{sinc}(\pi y/2)\ge0. \tag{8}$$
The polynomial factor in parentheses increases for $u\ge2.81$. For $y\ge2$ use the absolute bounds
$$ |g'''(y)|\le 35(By)^3 e^{-By^2},\qquad
 |g^{(4)}(y)|\le25(By)^4 e^{-By^2}.$$
These follow by differentiating the complex exponential, with $|2By-iw|\le2.1By$ and $By^2\ge11.24$.

### Sign in (5)

Write $\omega=2\pi |x|$. Divide the right side of (5) by
$$C=B^4\exp[-B_*-(B-B_*)1.8^2].$$
For $1\le y\le1.8$ the normalized lower bound in (8) can be evaluated at $B_*$, and for $y\ge2$ the normalized absolute bound can also be evaluated there. Keep only the positive contribution with $k=1$ and $0\le t\le.8$. On each successive bin of width $.05$ lower bounds for $g^{(4)}(1+t)/C$ are
$$ .19,\ .67,\ .93,\ 1.01,\ .97,\ .87,\ .73,\ .58,\ .44,\ .32,\ .22,\ .15,\ .099,\ .061,\ .036,\ .019.$$
For $y\in[l,r]$ take the powers $y^4$ and increasing polynomial factor at $l$, and the exponential and sinc at $r$. The integral of this step lower bound times $t^2$ exceeds $.034$.

Only $y=k+t\ge2$ can contribute adversely. The sum of normalized absolute masses there is below $.0285$, and its second moment in $t$ is below $.0123$. Indeed put $a=\max(k,2)$, $d=a-k$, $L=2B_* a-4/a$. The bounds for term $k$ are
$$ H_k=\frac{25k a^4 e^{-B_*(a^2-1)}}{L},\qquad
 H_k(d^2+2d/L+2/L^2).$$
Use $\log(y/a)\le(y-a)/a$, the tangent bound for $-y^2$ and integrate the resulting exponential. For $k\ge3$ both sequences have successive ratios less than $1/2$.

* If $0<\omega\le4$, then $1-\cos(\omega t)\ge.19\omega^2t^2$ on $[0,.8]$ by decreasing sinc at half argument, and $1-\cos(\omega t)\le\omega^2t^2/2$ everywhere. Thus the normalized integral is at least $(.19\cdot.034-.0123/2)\omega^2>0$. This also gives $R(0)>0$ by (5) and continuity.
* If $4\le\omega\le10$, on $[.1,.4]$ we have $1-\cos(\omega t)\ge1-\cos(4t)$ since $(\omega+4)t\le2\pi$. The gain is at least $.58(.30-(\sin(1.6)-\sin(.4))/4)>2\cdot.0285$.
* For $\omega\ge10$ integrate on $[.05,.4]$. The gain is at least $.58(.35-2/\omega)>2\cdot.0285$.

### Sign in (6)

For $0<v\le1/4$ the bracket for $k$ is exactly
$$\frac12\int_0^v(v-t)^2[-g'''(k-t)-g'''(k+t)]\,dt.$$
For $k=1$ both terms have good sign and the first contributes at least $14e^{-B}$ on $[0,v/2]$ inside the square brackets. For either choice of sign the sum of adverse terms, with weights $k$, is below $3e^{-B}$. Indeed they require $y\ge2$. For $k=2$ bound at $a=2$, for $k\ge3$ at $a=k-1/4$, using $35k(B_*a)^3 e^{-B_*(a^2-1)}$ after division by $e^{-B}$. Both monotonicities follow by differentiation. From $k=3$ use twice the first term. Since $\int_0^{v/2}(v-t)^2dt$ is $7/8$ of the total, the sign is strict.

For $1/4\le v\le1$, write $\delta=1-\alpha\cot\alpha\in[0,1]$ with limit zero. For $S(t)=\operatorname{sinc}(\alpha t)$ we have $-S'(t)\ge t\delta S(1)$ on $[0,1]$ by averaging $w\sin(wt)$ and concavity of sine. Also $S(1+v)\le S(1)$. The first bracket divided by $g(1)$ therefore exceeds or equals
$$ e^{Bv(2-v)}[1+\delta(v-v^2/2)]-e^{-Bv(2+v)}-4Bv-2v\delta.$$
The coefficient of $\delta$ is nonnegative since $(1-v/2)e^{Bv(2-v)}>2$ by log concavity and the endpoints. The remaining expression increases in $B$, using $(2-v)e^{Bv(2-v)}>4$. At $B_*$ it is greater than $.3$. On $[1/4,3/4]$ it increases by $(1-v)e^{B_*v(2-v)}>2$ (again log concavity and endpoints). On $[3/4,1]$ use $e^{15B_*/16}-1-4B_*>.3$.

For $k=2$ discard the nonnegative $g(2-v)$. After division by $e^{-B}$ the adverse sum for $k\ge2$ is bounded by
$$ \sum_{k\ge2}k(1+4B_*k+\pi)e^{-B_*(k^2-1)}
 +\sum_{k\ge3}k e^{-B_*((k-1)^2-1)}<.03.$$
Here $|S'|\le\pi/2$ and the bounds decrease in $B$. Both tails are bounded by twice their first term. As $g(1)\ge (2/\pi)e^{-B}$ this proves the sign throughout. All estimates include the limiting case $b=0$.
