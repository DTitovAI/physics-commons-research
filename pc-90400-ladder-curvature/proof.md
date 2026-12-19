# Sharp log curvature for jamming on every finite open ladder

Denis Titov · Independent researcher · [PC-90400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90400)

## Result

For the random greedy independent set on the open two-row square ladder let $p_{n,h}$ be the probability of $h$ empty columns, and write $a_{n,h}=p_{n,h}/(2\binom{n-h-1}h)$. For $n\ge5$, $1\le h<\lfloor(n-1)/2\rfloor$, put $Q=a_{n,h-1}a_{n,h+1}/a_{n,h}^2$. I obtain
$$
 Q^n \ge (2335725/2226064)^5
$$
with equality only at $(5,1)$. This is a computer-assisted proof. It uses [run formulas](runs.md), the [interval certificate](certificate.md) and [replay](check.py).

[Zhang and Cui](https://github.com/DelicateNorman/ladder-jamming-curvature/blob/50c1d54a8bff85803b63ee41d316a07d04c00622/proof.md) derive the run series, exhibit the equality case, check through 320 and give an eventual bound. The step here is to compare the two coefficient laws along one interpolation. It gives a uniform error for their log ratio even at either endpoint, without separate asymptotic regimes.

## 1. A positive coefficient functional

Write $m=n-1,\ t=m-2h,\ N=m-h=t+h,\ \rho=h/m,\ u=h/N$. Allow every layer for now, including $h=0$ and $t=0$. Use $z=ry$ and the analytic functions of [runs.md](runs.md):
$$
 F(y)=(1-y)(1+k(y)),\qquad a(y)=(EH)^2(ry),\quad H=1/S,\quad F(y)=H(ry)/4 .
$$
The generic half-probability is
$$
 \tilde p_{n,h}/2=r^{-t}4^{-h-1}[y^t]a(y)F(y)^{-h-1}.
$$
It equals $p_{n,h}/2$ except at $h=0$, where one must add $r^{-m}[y^m]R_0(ry)$ to get the true half-probability.

For $0\le s\le1$ define
$$
 F_s=1-y+s(F-1+y),\qquad L_s(f)=[y^t] f F_s^{-h-1},\qquad
 \mathcal E_s f=L_s(f)/L_s(1).
$$
At zero $L_0(1)=\binom{N}h$. Write $\|f\|_0$ for the sum of absolute Taylor coefficients at zero. The certificate gives $\|k\|_0<0.211$. Each coefficient of $1/F_s$ differs from one by at most $0.211/(1-0.211)$ by geometric expansion of $(1+s k)^{-1}$. All coefficients lie between $0.73$ and $1.27$. In the convolution for $L_s(y^i)$ add $i$ to the index in the first factor to inject its summands into those of $L_s(1)$. Each old summand is at most twice the new one. Thus
$$
 |\mathcal E_s f|\le2\|f\|_0 . \tag{1}
$$

## 2. Expansion without dividing by a boundary variance

Set $V=(1-u)F_s+u yF_s'$ and let $x$ be its zero in $[0,1]$. Indeed $F_s'<0,\ F_s''\le0$ there by the certificate, so $V'<0$ and the endpoint signs suffice. This includes $x=1$ at $h=0$ and $x=0$ at $t=0$. In particular
$$
 u=\frac{F_s(x)}{F_s(x)-xF_s'(x)},\qquad
 \rho=\frac{F_s(x)}{2F_s(x)-xF_s'(x)},\qquad N^{-1}=(1+u)/m .
$$
For fixed parameters define
$$
 D_s f=y F_s(y)\frac{d}{dy}\left(\frac{f(y)-f(x)}{V(y)}\right).
$$
The divided quotient is analytic through $x$ and on the closed unit disk by the inverse bounds in the certificate. Take the zero residue of the derivative of
$y^{-t}F_s^{-h}(f-f(x))/V$ at zero. The derivative of the first two factors contributes $-N V y^{-t-1}F_s^{-h-1}$, so
$$
 \mathcal E_s f=f(x)+N^{-1}\mathcal E_s D_s f
 =\sum_{j=0}^6 f_j N^{-j}+N^{-7}\mathcal E_s D_s^7 f,\qquad f_j=(D_s^j f)(x).
 \tag{2}
$$
No endpoint has been excluded in the residue calculation.

Let $g=k/(1+s k)$. Differentiate in $s$ at fixed $m,h$. Applying (2) yields
$$
 \partial_s\log L_s(1)=-(h+1)\mathcal E_s g
 =-m\rho g_0+b_g+c_g/m+e_g ,
$$
$$
 b_g=-g_0-u g_1,\qquad c_g=-(1+u)(g_1+u g_2).
$$
At the terminal $s=1$ apply (2) to $a$ and take the logarithm:
$$
 \log\mathcal E_1 a=b_a+c_a/m+e_a,\qquad
 b_a=\log a_0,\qquad c_a=(1+u)a_1/a_0.
$$
For $m\ge2048$, the [certificate](certificate.md) proves the following bounds with derivatives in $\rho$ at fixed $s$:
 
| Term | $\lvert b''\rvert$ below | $\lvert c''\rvert$ below | $m^2\lvert e\rvert$ below |
|---|---:|---:|---:|
| interpolation | 10 | 193 | 36 |
| terminal | 29 | 42 | 1 |

It also gives $\mathcal E_1 a>0.99$. At $h=0$, $L_1(1)>0.73$. Hence the absolute relative correction to the generic probability is at most $4\cdot10^8\,2^{-m}/(0.73\cdot0.99)$ by the radius-two bound on $R_0$. Its effect on the log is below $1/m^2$ for $m\ge2048$, by $|\log(1+v)|\le 2|v|$ for $|v|\le1/2$ and the decrease of $m^2 2^{-m}$.

Subtracting the log count, modulo the affine term $-t\log r-(h+1)\log4$, now gives
$$
 \log a_{n,h} \equiv m f(\rho)+b(\rho)+c(\rho)/m+R_{m,h},
 \qquad f=-\rho\int_0^1 g_0\,ds ,
$$
where $b,c$ are the corresponding integrals plus the terminal terms. We have $|b''|\le39,\ |c''|\le235,\ |R_{m,h}|\le38/m^2$. These smooth terms extend to the endpoints by the simple zero of $V$.

## 3. Main curvature and the overlap of the two proofs

For $0<\rho<1/2$ put $\Psi_s=-(1-2\rho)\log x-\rho\log F_s(x)$. The derivative in $x$ vanishes by $V(x)=0$. Consequently $\partial_s\Psi_s=-\rho g_0$ and $f=\Psi_1-\Psi_0$. Its two components have $\rho$ derivatives $\log(x^2/F_s(x))$ at their respective stationary points. At $s=1$ abbreviate
$$
 B=-F'(x),\quad G=-F''(x),\quad P_*=2F+xB,\quad L=B(F+xB)
$$
with $F$ evaluated at $x$. Differentiation gives
$$
 d\rho/dx=-(L+xGF)/P_*^2,\qquad
 \Psi_1''=-P_*^3/[xF(L+xGF)].
$$
For $s=0$ we have $\Psi_0''=-1/[\rho(1-2\rho)(1-\rho)]=-P_*^3/(xFL)$ using the same $\rho$ in the last expression. Subtract before bounding:
$$
 f''=\frac{P_*^3 G}{L(L+xGF)}>5/14 .
$$
The certificate checks the reciprocal directly on the entire closed interval in $x$. The formula extends by continuity, despite the two separate singular terms.

For an interior triple the centered second difference of a smooth term is the integral of its second derivative against a triangular kernel of mass $1/m^2$. The remainder needs only a bound on its values. We obtain for every $m\ge2048$
$$
 m\log Q\ \ge\ \frac5{14}-\frac{39+4\cdot38}{m}-\frac{235}{m^2}
 >\frac14>5\log(2335725/2226064),
$$
the last comparison following from $\log(1+w)\le w$. This gives strictness for $n\ge2049$ since $n>m$.

For $5\le n\le2048$, [finite.py](finite.py) checks all 1,045,506 triples as described in [runs.md](runs.md). Apart from the equality case it verifies $n(Q-1)>3/10$, whence $Q^n>13/10>(2335725/2226064)^5$ by Bernoulli's inequality and integer arithmetic. At $(5,1)$ the three averages are $1483/6300,\ 373/4725,\ 1/36$, giving equality. This exhausts all permitted triples.
