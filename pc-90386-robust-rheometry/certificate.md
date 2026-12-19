# Verification of the bounds

The executable part is [check.py](check.py) with its [recorded output](checks.txt). Run with assertions enabled, Python 3 standard library. All comparison endpoints are rational.

## 1. Covering every window

This section uses [proof.md](proof.md), §3. Evaluate at $h=i/2000$ for $0\le i\le2000$. Define $M(x,y)=\int_0^1\log(x+yv^2)dv$. With $G=M(C,L)+M(D_1,-R)$ and $H=M(C+D_1,L-R)$,
$$
 U=\log4+2G-H-M(D_1-C,-R-L),\qquad J=\log4+2G-2H.
$$
The program uses $\log x-\sum_{j=1}^9(-y/x)^j/(j(2j+1))$ for $M(x,y)$. The absolute ratio is at most $1/10$ and the series tail is at most $10^{-10}/(10\cdot21\cdot0.9)$. Errors of $10^{-9}$ on $J,U$ individually suffice. The tests show at the grid points
$$
 J-0.67545 U>10^{-5},\qquad \text{each left side of (2)}<0.996 .
$$

The following deliberately loose bounds interpolate without any floating-point assumptions. On each segment of the table, $5.36<l,r<9.90$, $r-l>2.04$, $|l'|,|r'|<2.4$ and $|l''|,|r''|<0.025$ with derivatives in $h$. Indeed $Q'$ lies between 0.989 and 1.011, $w<2.265$, $|L'|\le0.076$, $|R'|\le0.015$, $L+R\le0.187$, and $2\epsilon w^2<0.025$. These estimates also apply for either choice of the inward motion set to zero. For $l,r,l+r$ the absolute log derivatives are at most 0.45 and the absolute second log derivatives at most 0.21. For $r-l$ use 2.36 and 5.6 respectively by $|(\log f)''|\le|f''|/f+(f'/f)^2$. Thus $U>4$, $|U'|<4.7$, $|U''|<6.7$, $|J''|<1.7$. The interpolation error for the objective difference is at most $12/(8\cdot2000^2)$ by the linear interpolation remainder. The knots lie on the grid.

For each individual squared cap expression in (2), the absolute log derivative is below 12. In detail $Z$ contributes at most $2(0.012+4.7/4)$, the inverse of $L$ or $R$ contributes at most 1, the squared numerator contributes at most $6(0.45)$, the difference of squares at most $2.36+0.45$ by factoring, and the last linear factor at most $0.45$. The nearest grid point is within $1/4000$, so the bound is at most $0.996/(1-12/4000)<1$. This proves the required inequalities over the continuum.

For the auxiliary constants of the compression lemma, $\kappa(w)=(0.989/1.011)(a+0.989w)/(a+1.011w)>0.96$. The code also bounds the logarithm ratio from below using $1.434$ for the inner argument.

## 2. An upper bound for capped surviving measures

Write a physical $t$ range as $[c,d]$ and its $y$ image as $[y_0,y_1]=[d^{-2},c^{-2}]$. Take a core $[l,r]=[(d-R)^{-2},(c+L)^{-2}]$ with $l<r$ and $L,R\ge0$. Use
$$
 C_0=1-y_1^2,\quad K_0(y,z)=\log(C_0/|y-z|),\quad
 H=\log\frac{4 C_0}{r-l},\qquad
 \beta=\frac{-2\log((\sqrt l+\sqrt r)/2)}{H}.
$$
The kernel in (1) dominates $K_0$. Thus any feasible $\lambda$ has $K_0$ potential at most one on the whole measured interval. For points off the support this follows by convexity on gaps and monotonicity outside the extremes. The one-sided limits from a gap agree with the finite values at its ends by monotone convergence on the nearer side and continuity on the farther side. The zero measure needs no argument.

Let $\gamma$ be the arcsine probability of $[l,r]$, and take the dual measure
$$
                 d\eta(z)=(\sqrt{lr}/z+\beta-1)\,d\gamma(z).
$$
The tests check $\sqrt{l/r}+\beta-1>0$, giving positivity. The mass is $\beta$ since $\int d\gamma(z)/z=1/\sqrt{lr}$. The residual
$$
                 R_0(y)=-\log y-\int K_0(y,z)\,d\eta(z)
$$
vanishes on $[l,r]$. Indeed the Cauchy integral $\int (y-z)^{-1}d\gamma(z)$ equals $1/\sqrt{(y-l)(y-r)}$ with branch asymptotic to $1/y$ for the reciprocal, by the cosine substitution followed by the tangent half-angle substitution. On the interior its upper trace has zero real part. Partial fractions in $1/(z(y-z))$ cancel the derivative of $-\log y$. Equivalently one can differentiate at $y+i\varepsilon$ and integrate the real derivative over compact interior segments before taking the limit. The residual is continuous up to both endpoints by integrability of the square-root densities against the log. Its constant is zero by integration against $\gamma$, using the mass and the constant $K_0$ potential $H$ of $\gamma$. For $y$ outside the core,
$$
            R_0'(y)=\frac{\operatorname{sign}(y-r)(\sqrt{lr}/y+\beta-1)}
                                {\sqrt{|y-l||y-r|}} .
$$
Consequently at distance $h$ from the core, with $z_*$ any positive lower bound on the segment from $y$ to the core,
$$
 R_0(y)\le 2\max(0,\sqrt{lr}/z_*+\beta-1)\sqrt{h/(r-l)} .
$$
By integration in either order, $\int F\,d\lambda\le\beta+\int(R_0)_+\,d\sigma$. If the retained density in $t$ is at most $p$ on the two outer strips, its density in $y$ is bounded there by $p\,y^{-3/2}/2$. The code divides each strip in $y$ into 256 equal parts and uses the left endpoint for $z_*$ and the largest distance for $h$. The multiplier at every such endpoint is positive in the tests.

## 3. Two splits

Set $a_0=5.36931$, $b_0=9.89898$. These outer enclosures only enlarge the possible support.

- With $m=7.647$, either the lower half of the design in $t$ lies in $[a_0,m]$, or the upper half lies in $[m,b_0]$. For the first range take $(L,R)=(0.12,0.04)$ and for the second $(0.075,0)$. With $p=0.235$ both upper bounds are below 0.67627. This works whenever the corresponding retained half satisfies the stated strip caps. For a nondecreasing design density $g$, $g(t)(B_0-t)\le1$ at almost every point. This gives the cap near $a_0$. On the lower half, from any retained point to the median there is a nonnegative amount of mass, and from the median to $B_0$ there is mass $1/2$. Hence $g(t)\le(1/2)/(B_0-m)$ if the median is at most $m$. On the upper half $g(t)\le(1/2)/(B_0-t)$, sufficient up to $m+0.075$. The same proof allows an initial interval of zero density.
- For the unrestricted statement split at $m=1/\sqrt{0.0171734}$, with the square root rounded down to a multiple of $10^{-24}$ before division. Either side contains a half, splitting any atom if necessary. Use $(L,R)=(0,0)$ on each side. No strip contribution remains and the two bounds are below 0.67814. This reproduces the split argument of Zhang and Cui with a dual potential.

Here the restricted value optimizes (1) over densities in the stated coordinate. No condition on a density is imposed on the finite designs used for the universal lower bound.

## 4. Why taking just the two extreme halves cannot finish the upper bound

There is even a near match for the relaxed game in which the adversary may only keep the lowest or highest half by $t$. For $m=7.63205$ put half of the probability on each of $[a,m]$ and $[m,b]$ in $t$, using on each piece $[c,d]$ the arcsine law in $y$ on $[d^{-2},c^{-2}]$. The two halves are unambiguous since there are no atoms. For each retained extreme half use as witness that arcsine probability divided by $H_0=\log(4/(c^{-2}-d^{-2}))$. It is dominated because $H_0>2$. Its logarithmic potential is at most one, hence so is its Green potential. The objective is
$$
 -2\log((1/c+1/d)/2)/H_0>0.67804
$$
on **both** halves by the final test. With the preceding upper split this bounds the relaxed game to width 0.00010. It shows that keeping only the two extreme halves, even with exact inner optimization, cannot give an upper certificate within 0.001 of the current constructive lower bound. This witness makes no claim about arbitrary subsets of this particular design.

## 5. Arithmetic

The logarithm routine reduces to $1\le x<2$ by powers of two, then uses $2\operatorname{arctanh}((x-1)/(x+1))$ through 22 terms, also at $1/3$ for $\log 2$. With unit $10^{-24}$ the initial fixed-point argument loses at most one unit and its square at most three. Each subsequent power step increases absolute error by at most four units since the factors have size at most one. Allow one more per integer quotient. The omitted tail is at most $2(1/3)^{45}/(45(1-1/9))$. Including the at most 12 binary shifts gives error below $10^{-17}$. The square-root routine uses integer square roots after downward rounding of the scaled radicand, and adds one unit for an upper bound. All other operations are rational. The enclosure is a verification of scalar inequalities used in the written proof.
