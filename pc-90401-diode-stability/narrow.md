# Narrow Gaussians

Assume $p\ge7/2$ and use (3)–(4) of [interpolation.md](interpolation.md).

### The tilt and the Fourier sign

Write $\mu_n$ for the average of $u$ under the probability on $[-b,b]$ proportional to $e^{-p(n-u)^2}$. Set $D_n=pn\mu_n$. Then
$$0\le\mu_n\le\min(1/4,pn/24),\qquad
 a_n=2pn(n-\mu_n),\qquad A_n=pn^2-D_n-3/2.$$
Indeed at tilt $t=2pn$ the conditional mean at fixed $|u|=r$ is $r\tanh(tr)$, increasing. Dropping the decreasing factor $e^{-pr^2}$ can only raise its average by the covariance inequality. The resulting mean is $b\coth(tb)-1/t\le tb^2/3$ by the partial fraction expansion of $\coth$ (or its power-series inequality after clearing $\sinh$). In particular $a_n>3$. For $y>0$,
$$1-\cos y\le3(1-\operatorname{sinc}y).$$
On $[0,\pi]$ differentiate $y(2+\cos y)-3\sin y$ to get $2(1-\cos y)-y\sin y\ge0$. On $[\pi,2\pi]$ use $\sin y\le0$, and beyond use $1/y\le1/(2\pi)$. This proves strict positivity in (4) for $0<v\le1$.

### Isolating the nearest positive node

Use $n=1$ on $[0,3/2]$ and a nearest integer $n\ge2$ on $[3/2,\infty)$. Omit integer points for the moment. Write $z=z_n$, $A=A_n$, $D=D_n$. By the sine product,
$$T_n(t)=\frac{\operatorname{sinc}(\pi n\sqrt t)}{1-t}=\prod_{m\ne n,\ m\ge1}(1-n^2 t/m^2).$$
Between the adjacent other zeros, $\log|T_n|$ is concave. At $1$ its value is $-\log 2$ and its derivative is $-3/4$ by expansion. The segment from $1$ to $x^2/n^2$ crosses no other zero. Jensen at $n$ gives $K(x)/K(n)\ge\exp[-p(x^2-n^2)+2p\mu_n(x-n)]$. Hence
$$\frac{K(x)}{\operatorname{sinc}^2(\pi x)}\ \ge\
\frac{4K(n)}{z^2}\exp[-Az-D(\sqrt{1+z}-1)^2]. \tag{7}$$

We use $A\ge1.48$, $A-\log(1+A)-D>.06$ and $D/A^2\le1/4$. For $n=1$ on $[3.5,6]$ replace $D$ by $p^2/24$ and $A$ by $p-3/2-p^2/24$. The latter increases, and the lower bound for $A-\log(1+A)-D$ is concave. Its second derivative is
$$-\frac{1+A/(1+A)}{12}+\frac{(1-p/12)^2}{(1+A)^2}<0.$$
Check the endpoints. The upper bound on $D/A^2$ decreases there since $A/p$ increases. For $p\ge6$ use $A\ge3p/4-3/2$ and $D\le p/4$, with the worst bounds at 6. For $n\ge2$ use $A\ge7pn^2/8-3/2$ and $D\le pn^2/8$ with $pn^2\ge14$.

For $-1\le z<0$ put $r=-z$. Then $Ar-\log(1+Ar)\ge (A-\log(1+A))r^2$ by the integral of $t/(1+t)$. Also $(1-\sqrt{1-r})^2\le r^2$. Thus the exponential in (7) exceeds $1-Az$ by at least $.06z^2$. For $0<z\le1.25$ put $y=Az$. The exponential is at least $e^{-y-y^2/4}$. For $0<y\le1$, $e^{-y}\ge1-y+y^2/3$, and allowing for the extra exponential costs at most $y^2/4$. For $1\le y\le2$ the gap over $1-y$ is at least $e^{-3}$ and for $y\ge2$ at least one. In all cases the gap exceeds $.03z^2$. Thus (7) pays for the $n$ term in (3) with at least $.12K(n)$ left over.

### Other terms

For $m\ge2$,
$$K(m)/K(1)\le e^{-p(m-1)(m+1/2)}$$
by comparison inside the average. On $0\le x\le3/2$, $1-x^2/m^2\ge7/16$ for all $m\ge2$. The sum of these remaining terms in (3) is at most
$$K(1)\sum_{m\ge2}4(6+3pm^2)e^{-p(m-1)(m+1/2)}<.04K(1).$$
This proves the strict gap including at zero by continuity of the divided expression.

For $x\ge3/2$ all terms $m<n$ are negative. Indeed $z_m\ge1/m$ and $A_m>m$. The first term is at most $-2K(1)/x^2$ since $z_1\ge1.25$ and $A_1-1/z_1>.5$. For $m>n$, $1-x^2/m^2\ge1/(2m)$ and $x<m$. The remaining positive terms, multiplied by $x^2$, sum to at most
$$K(1)\sum_{m\ge3}4m^2(4m^2+2pm^3)e^{-p(m-1)(m+1/2)}<K(1).$$
Both series bounds follow by taking $p=7/2$ termwise and using $1.01$ times the first term, since consecutive ratios are below $.001$. Thus $R\ge0$ everywhere by continuity. This finishes this range.
