# VI. Symmetric examples attaining the threshold and the rate

These examples test [V](5-static.md) under separate spectral positivity. We do not assume that they arise from a gauge measure. They have nonnegative energies in both variables, $Z(0,t)=Z(r,0)=1$, positive finite-time force and a strictly positive square rate. The failure occurs at an interior distance.

Fix $0<\alpha\le1$, $m=1+1/\alpha\ge2$, $0<\lambda\le1$, $q=\lambda/(m+\lambda)$. Thus $q$ ranges over $(0,p]$ with $p=1/(m+1)$. For $-1\le x\le1$ put
$$
 A(r)=\frac r{1+r},\quad B(r)=\frac r{3+r},\quad s(r)=\frac{1+r}{3+r},\quad
 f_x(r)=(1-x)B(r)+(1+x/2+|x|^m/m)A(r).
$$
Use a probability $\mu$ obtained by normalizing the following finite measure, with the density taken as zero at zero:
$$
 \sum_{n\ge1} e^{-2^{n\lambda}}\delta_{2^{-n}}+
 \mathbf1_{[-1,1]}(x)e^{-M|x|^{-\lambda}}\,dx .
$$
The constant $M$ is fixed below. Define
$$
 U(r,t)=\int e^{-t f_x(r)}\,d\mu(x),\qquad
 Z(r,t)=e^{-\sigma rt}U(r,t)U(t,r).
$$
Both coefficients in $f_x$ are nonnegative. For $a>0$, $c\ge0$, expanding $e^{-cr/(a+r)}=e^{-c}\exp(ca/(a+r))$ gives a Laplace mixture with nonnegative energies (powers of $(a+r)^{-1}$ are gamma transforms). Products and mixtures preserve this property. Symmetry, the axis normalizations and $Z\le e^{-\sigma rt}$ follow immediately. Boundedness of $f_x$ gives square rate $\sigma$. Smoothness holds in both positive variables by differentiation under the integral.

## The energy and remainder

The unique minimizer of $f_x(r)$ in $x$ is
$$
 x_*=\operatorname{sign}(s-1/2)|s-1/2|^\alpha .
$$
It stays in a fixed compact subinterval of $(-1,1)$ for each fixed $\alpha$. Full support, boundedness of $f_x$ and the Laplace principle (retain any neighborhood of the minimizer) give
$$
 V(r)=\sigma r+A(r)\left(1+s(r)-\frac{|s(r)-1/2|^{1+\alpha}}{1+\alpha}\right).
$$
This has the required tangent order at $r=1$ and is analytic for $\alpha=1$. With $\phi(x)=|x|^m/m$, put
$$
 D_x=\phi(x)-\phi(x_*)-\phi'(x_*)(x-x_*),\qquad
 f_x(r)-f_{x_*}(r)=A(r)D_x .
$$
Uniformly, $c_m|x-x_*|^m\le D_x\le C_m|x-x_*|^2$. For the lower inequality divide by the $m$th power of the difference and scale the difference to one by homogeneity and reflection. The resulting continuous strictly positive function of the starting point has positive infimum, since at infinity it tends to a positive constant or grows. The upper bound follows from bounded second derivative.

For $\tau=tA(r)\ge1$ we have
$$
 \int e^{-\tau D_x}\,d\mu(x)\ge \exp(-C\tau^q). \tag{15}
$$
For large $\tau$ let $\delta=\tau^{-1/(m+\lambda)}$. If $|x_*|\ge\delta$ take an interval of length $1/\tau$ from $x_*$ away from zero. Its density is bounded below by a constant times $e^{-M\delta^{-\lambda}}$ and $\tau D_x=O(1)$. Otherwise use $[\delta,2\delta]$ where $D_x=O(\delta^m)$ by homogeneity. Both costs are $O(\tau^q)$ including the log length. Enlarge the constant for bounded $\tau$. In particular $H(r,t)=\log Z(r,t)+tV(r)=O(t^q)$ locally uniformly, since $|\log U(t,r)|\le Cr$. At $r=1$ this error has magnitude at least $c t^q$ for large time: split half of the weight exponent off for summability and minimize $|x|^{-\lambda}\min(1,M)/2+t|x|^m/(2m)$ by scaling.

## Positive force

With expectation tilted by $e^{-t f_x(r)}$,
$$
 -(\log U)_{rt}=\mathbb E f'_x-t\,\operatorname{Cov}(f_x,f'_x).
$$
The derivative $f'_x$ is nonnegative and uniformly Lipschitz in $x$. Subtract $f_{x_*}$ and $f'_{x_*}$ (the latter meaning fixed-label derivative) in the covariance. The lower estimate on $D_x$ and Hölder give
$$
 t|\operatorname{Cov}(f_x,f'_x)|\le C\tau\,\mathbb E D_x^{1+1/m}.
$$
For $\tau\ge1$ the tilted tail at $v$ is at most $\min(1,\exp(C\tau^q-\tau v))$ by (15). Integrate from zero to $2C\tau^{q-1}$ and then use $e^{-\tau v/2}$ on the rest. The right side is $O(\tau^{1-(1-q)(1+1/m)})=O(1)$ since $\lambda\le1$. At smaller $\tau$ use boundedness. This applies to the transposed factor too, so fix $\sigma$ large enough that $-g_{rt}>0$ everywhere.

## Two subsequences

At $r=1$ the energy and derivative are
$$
 f_x(1)=3/4+|x|^m/(2m),\qquad
 f'_x(1)=7/16-x/16+|x|^m/(4m).
$$
Let $d=2^{-n}\downarrow0$ and
$$
 c_0=\frac{2^\lambda-1}{1-2^{-m}},\qquad
 t=2mc\,d^{-m-\lambda},\qquad c\in\{c_0,c_0/2\}.
$$
After removing the common energy, an atom at $x=dy$ has negative log weight $d^{-\lambda}L_c(y)$ up to normalization, where $L_c(y)=y^{-\lambda}+cy^m$ on dyadic $y$. At $c_0$ the only minima are $1,1/2$. At $c_0/2$ only 1 minimizes. Indeed consecutive differences change sign just once, with equality for the pair $y,y/2$ at $c=c_0 y^{-m-\lambda}$. In each case there is a fixed gap to all other dyadics. Their total relative weight is exponentially small in $d^{-\lambda}$, by using half the gap and summing $\exp[-(L_c(y)-\min L_c)/2]$ over the two-sided dyadic grid.

Choose, for instance,
$$
 M=(2+c_0)\left[1+\left(\frac{2+c_0}{c_0/2}\right)^{\lambda/m}\right].
$$
The continuous background has scaled action $M|y|^{-\lambda}+c|y|^m\ge 2+c_0$ by splitting at $|y|^m=(2+c_0)/(c_0/2)$. Both atomic minima are at most $1+c_0$. Since the integration length in $x$ is bounded, the background contribution is exponentially small as well, including after any fixed polynomial factor.

At $c_0$ the asymptotic mixture therefore has equal weights on $d,d/2$. The covariance is one quarter of the product of the two differences up to exponentially small errors. Its contribution is
$$
 -t\,\operatorname{Cov}(f_x,f'_x)
 = \frac{2^\lambda-1}{128}\,d^{1-\lambda}+o(d^{1-\lambda}).
$$
Indeed $t(f_d-f_{d/2})=(2^\lambda-1)d^{-\lambda}$ and $f'_d-f'_{d/2}=-d/32+O(d^m)$. At $c_0/2$ this covariance contribution is exponentially small. The direct mean differs from $7/16$ by $O(d)$ and the entire transposed mixed derivative at $(1,t)$ is $O(t^{-2})$ from the uniform bound on $f'_x(t)$ and boundedness of $f_x(t)$.

Thus for $\lambda=1$ the two limiting forces are $V'(1)+1/128$ and $V'(1)$. For $0<\lambda<1$ the first subsequence attains the power in (13), since
$$
 \frac{1-\lambda}{m+\lambda}=\frac{\alpha-(1+2\alpha)q}{1+\alpha}.
$$
This proves sharpness within the specified class. No statement of sharpness for actual Wilson measures follows.

[Main statement](proof.md) · [Checks and prior work](audit.md)
