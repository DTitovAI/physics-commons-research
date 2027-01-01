# The torsion maximum in every scalene nonacute triangle

Denis Titov · [PC-91678](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91678)

## 1. Statement and scope

Let $-\Delta u=1$ in the triangle and $u=0$ on the boundary. Let $P$ maximize $|\nabla u|$ on the boundary, $M$ be the midpoint of the longest side and $H$ the foot of the altitude to it. For a scalene triangle with a right or obtuse angle,

$$
                       |P-H|<|P-M|.
$$

This is Conjecture 3 of Q. Li, S. Xie, H. Yang and R. Yao, [On the location of the maximal gradient of the torsion function over some non-symmetric planar domains](https://arxiv.org/abs/2406.04790). We use their Theorem 1.3 to place the maximum on the longest side. We construct its exact coordinate there and compare it to the midpoint of $MH$ by two uniform inequalities. The comparison in §§4–6 is computer assisted. The [integer certificate](check.cpp) is part of the proof.

Normalize the longest side to $[0,1]$ on the real axis, with the third vertex above it. The similarity rescales $u$ by the square of length, so it preserves the comparison. Interchange ends if necessary. The angles at 0 and 1 are $\pi a,\pi b$ with

$$
0<a<b,\quad s=a+b\le1/2,\quad r=(b-a)/s\in(0,1).
$$

Use $I_t(A,B)$ for the regularized incomplete beta integral from 0 to $t$, with integrand $x^{A-1}(1-x)^{B-1}/\mathrm B(A,B)$. Define

$$
 w=\frac{\tan(\pi a)}{\tan(\pi a)+\tan(\pi b)}
   =\frac{\sin(\pi a)\cos(\pi b)}{\sin(\pi s)} .
$$

By the two right triangles at the foot, $x_H=1-w>1/2$ and the comparison asks for $x_P>x_*:=3/4-w/2$.

## 2. The exact stress slope

Use the complex coordinate $Z=x+iy$. The Schwarz–Christoffel map from the upper half-plane is

$$
 f(z)=\frac1{\mathrm B(a,b)}\int_0^z t^{a-1}(1-t)^{b-1}\,dt .
$$

Take the branches positive on $(0,1)$ and continue in the upper half-plane. For completeness, its real boundary travels once around the triangle. The interval maps increasingly from 0 to 1, and the outer rays map to line segments making the prescribed angles. The limits at both infinities coincide since $f'(z)=O(|z|^{s-2})$. This gives the conformal bijection by the argument principle (equivalently transfer to the disk and use uniform convergence on concentric circles). In particular the coordinate along the base is $I_t(a,b)$.

Define a holomorphic function $h$ in the triangle by

$$
h(f(z))=\frac{\tan(\pi a)}{2}
-\frac{\tan(\pi a)+\tan(\pi b)}2\,I_z(1-2a,1-2b), \tag{1}
$$

where the complex integral uses the same branch convention. Choose a holomorphic double primitive $G$ with $G''(Z)=-i h(Z)$. We claim that the torsion function is

$$
                     u=-y^2/2+\Re G(Z)+\text{a real affine function}.
$$

Indeed $h$ stays bounded at the base vertices. At infinity $h(f(z))$ is $O(1+|z|^{1-2s})$ for $s<1/2$ and $O(1+\log|z|)$ for $s=1/2$, by integrating the derivative in (1). Multiplying by $f'(z)$ gives an integrable radial bound, respectively $O(|z|^{-1-s})$ and $O((1+\log|z|)|z|^{-3/2})$. The same bounds times the semicircle length tend to zero. Thus $G'$ has a common continuous limit at the top vertex. The analogous estimates at the two finite prevertices follow from boundedness of $h$ and integrability of $f'$. In particular $G$ and its first derivative extend continuously. This step includes a right angle at the top.

The displayed candidate has Laplacian $-1$. Along an edge of angle $\theta$ its tangential second derivative equals

$$
                     -\sin^2\theta+\Re(-i e^{2i\theta}h).
$$

This vanishes on the base since $h$ is real there. On the left side, $h-\tan(\pi a)/2$ is in $e^{-2\pi i a}\mathbb R$, by the phase of the derivative in (1) at $z<0$. On the right, $h+\tan(\pi b)/2$ is in $e^{2\pi i b}\mathbb R$ at $z>1$. Substitution of $\theta=\pi a,-\pi b$, respectively, gives zero in each case. Hence each trace is affine in arclength. The unique affine correction setting the three vertex values to zero enforces all the boundary data. Uniqueness for the Dirichlet problem proves the claim.

Along the open base $|\nabla u|=u_y$ by positivity and the inward normal derivative. The slope $u_{xy}=-\Im G''$ equals the real value of $h$. Equation (1) decreases strictly from a positive to a negative value. Consequently

$$
x_P=I_{t_*}(a,b),\qquad I_{t_*}(1-2a,1-2b)=w . \tag{2}
$$

## 3. Separating the two quantiles

Put $c=2/3$ and choose

$$
 t=(1-r)(1+csr)/2,\qquad 0<t\le1/2 .
$$

It suffices to prove the signs of two normalized logarithms

$$
 \mathcal G=\frac1r\log\frac{I_t(a,b)}{x_*}>0,\qquad
 \mathcal H=\frac1{sr}\log\frac{I_t(1-2a,1-2b)}{w}<0 . \tag{3}
$$

Indeed the second puts $t$ strictly below $t_*$ and the first puts its image strictly above $x_*$. The divisions remove the isosceles zero and another zero at small $s$. We next give expressions for (3) that extend over the **closed** rectangle $[0,1/2]\times[0,1]$. We use the extensions only to certify bounds in the original domain.

For a differentiable function $k$, let $[x,y]_k$ denote its divided difference, with derivative at equality. Use $g=\log\Gamma$, $D(x,y)=[x,y]_{\log}$, $B(x,y)=[x,y]_g$, $h_0=s/2$, and $\operatorname{sinc}(x)=\sin(x)/x$ with value 1 at zero. Set

$$
\begin{aligned}
J&=\operatorname{sinc}(\pi sr)/\operatorname{sinc}(\pi s),
& x_*&=1/2+rJ/4,\\
W&=D(1,1+csr),
& E(r)&=-(1-r)\log(1-r)/r,\\
L&=\log2-E(r)+(1-r)csW
  =\frac{(1-r)\log t-\log(1/2)}{r}.
\end{aligned}
$$

Here $E(0)=1,E(1)=0$. For $A>0$, $0\le Y<1$ write

$$
 F(A,Y,t)=1+A Y U(A,Y,t),\qquad
 U=\sum_{j\ge1}\frac{t^j b_j(Y)}{A+j},\quad
 b_1=1,\quad b_{j+1}=\frac{Y+j}{j+1}b_j .
$$

Expanding $(1-x)^{-Y}$ and integrating gives

$$
 I_t(A,1-Y)=t^A\frac{\Gamma(1+A-Y)}{\Gamma(1+A)\Gamma(1-Y)} F(A,Y,t).
$$

Write $\Delta F_{\log}(\kappa,A,V)$ for the value of $\log F(A,\kappa V,t)$ at $r$ minus its value at $0$, divided by $\kappa r$ at the same $s$. Section 4 evaluates this quantity also at zero parameters.

With $a=h_0(1-r),b=h_0(1+r)$, the expressions checked are

$$
\begin{aligned}
\mathcal G={}&(1-J/2)D(1+r,1+rJ/2)\\
 &+h_0\{L+B(1+a,1+h_0)-B(1+h_0,1+b)\}\\
 &+\Delta F_{\log}(1,a,1-b),\\
\mathcal H={}&cW-L\\
 &+\tfrac12\{ B(1/2+h_0,1/2+b)+B(1-b,1-h_0)\\
 &\hspace{31mm}-B(1+a,1+h_0)-B(3/2-h_0,3/2-a)\}\\
 &+\Delta F_{\log}(s,1-2a,1+r).
\end{aligned}\tag{4}
$$

For the first formula factor $b/s=(1+r)/2$ out of the beta normalization. For the second, Euler reflection and duplication give explicitly

$$
\frac{I_t(1-2a,1-2b)}{w}
=(1+csr)t^{-2a}
\frac{\Gamma(3/2-s)}{\sqrt\pi\,\Gamma(1+s)}
\frac{\Gamma(1+a)}{\Gamma(3/2-a)}
\frac{\Gamma(1/2+b)}{\Gamma(1-b)}
F(1-2a,2b,t).
$$

In particular the possibly small $\cos(\pi b)$ has canceled. Both ratios in (3) equal one at $r=0$ by symmetry. Subtracting their logs there gives (4) with no subtraction of nearly equal special function values.
## 4. Enclosing the power series

In the following formulas a subscript 0 means evaluation at zero $r$ with $s$ fixed. Store a function as the triple $(f,f_0,df)$ with $df=(f-f_0)/r$, extended by continuity. The rules are

$$
 d(fg)=df\,g_0+f\,dg,\quad d(1/(A+j))=-dA/((A+j)(A_0+j)).
$$

In both calls $dt=(cs(1-r)-1)/2$. The first uses $(dA,dV)=(-h_0,-h_0)$, the second $(s,1)$. Set $Y=\kappa V$, so $dY=\kappa\,dV$. Evaluate $U$ as triples, then use

$$
 Q=AVU,\qquad \Delta F_{\log}(\kappa,A,V)=dQ\,D(1+\kappa Q,1+\kappa Q_0).
$$

This formula works even for $\kappa=0$.

Throughout, $A,Y\in[0,1]$, $0\le t\le1/2$ and $|dA|,|dY|\le1$, $|dt|\le1/2$. The bound on $t$ follows by expanding $(1-r)(1+csr)$, and justifies intersecting its enclosure with $[0,1/2]$. Each factor in $b_j$ is in $[0,1]$, with difference quotient bounded by 1, hence $|db_j|\le j-1$. Also $|d(t^j)|\le j 2^{-j}$. Thus each term is between zero and $2^{-j}$ and its difference quotient is at most

$$
  2^{-j}\left((2j-1)/j+1/j^2\right)\le3\cdot 2^{-j}
$$

in absolute value. After term 23 add $[0,2^{-23}]$ to both values and $[-3,3]2^{-23}$ to the difference quotient. Uniform convergence proves the claimed continuous extensions.

## 5. Enclosures for the elementary and gamma terms

All series below are evaluated by nested multiplication.

* For positive $x,y$ set $z=(x-y)/(x+y)$. Use
  $D(x,y)=2\sum_{j\ge0}z^{2j}/((2j+1)(x+y))$.
  For $|z|\le1/2$ keep 21 terms (six suffice when $|z|\le1/16$). After factoring $z^{2m}$ from the inner tail after $m$ terms its value is in $[0,1]$, by the geometric bound $1/((2m+1)(1-z^2))$. When this range of $z$ is not certified use the bounds on $1/u$ between the two arguments. To evaluate a logarithm, reduce by factors of two and use $\log x=(x-1)D(1,x)$. For $E$ use monotonic decrease, since the derivative has numerator $r+\log(1-r)$.
* For $\operatorname{sinc}(\pi x)$ use decreasing monotonicity for $0\le x\le1/2$. At each endpoint use the nested series $1-v/(2\cdot3)(1-v/(4\cdot5)(\cdots))$ for $v=(\pi x)^2$. After the twelfth factor insert $[0,1]$ for the remaining nested factor by alternation. Use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 16 terms of each arctangent, bounding the remaining factor after removing the next power by $[-1,1]$.
* The secant $B$ is increasing in each argument by convexity of $\log\Gamma$. Evaluate the two endpoint pairs. With $X=x+16,Y=y+16$,
  $B(x,y)=B(X,Y)-\sum_{j=0}^{15}D(x+j,y+j)$ by recurrence.

For clarity, the only estimate for the shifted gamma term needed is

$$
\log u-\frac1{2u}-\frac1{8u^2}\le \psi(u)\le
\log u-\frac1{2u},\qquad \psi=(\log\Gamma)',\quad u>0.
$$

Indeed, on each unit interval the trapezoidal excess over the integral of $f(v)=1/v$ lies between zero and one eighth of the increase of $f'$ there, by the kernel $t(1-t)/2$ against $f''$ in the unit coordinate. Sum from $u$ to $u+m$. Add $(1/u-1/(u+m))/2$ to the trapezoid sum to get $\psi(u+m)-\psi(u)$ by recurrence. Now let $m$ tend to infinity. Convexity and recurrence bound $\psi(v)$ between $\log(v-1)$ and $\log v$ for $v>1$. This proves the estimate with its stated sign.

Average the estimate on the segment from $X$ to $Y$. The average of $1/v$ is $D(X,Y)$. By concavity and Taylor's formula the average of $\log v$ falls below $\log((X+Y)/2)$ by at most $(X-Y)^2/(24\cdot16^2)$, since $X,Y\ge16$. Thus $B(X,Y)$ belongs to

$$
 \log((X+Y)/2)-\frac12D(X,Y)-
 \left[0,\frac1{8\cdot16^2}+\frac{(X-Y)^2}{24\cdot16^2}\right].
$$

All averages have the same bounds at equal endpoints by continuity.

## 6. Finite check and consequence

Run [check.cpp](check.cpp) as specified in the README with no arguments. The interval endpoints are integers divided by $2^{44}$. The code takes all corner products, and for a positive denominator uses its appropriate extreme for each signed numerator endpoint. Integer floor and ceiling divisions round outwards, including for negative numbers. Assertions keep each stored endpoint strictly below $2^{61}$ in magnitude, so sums fit in signed 64 bits, and products and scaled numerators fit in signed 128 bits. In logarithm reduction the doubling step is used only below the unit scale. There are no floating point operations in the certificate.

The root box is the entire rectangle in $(s,r)$. A box passes only if the lower endpoint for $\mathcal G$ exceeds $1/2048$ and the upper endpoint for $\mathcal H$ is less than $-1/2048$. Otherwise bisect a longer edge in $(2s,r)$ and require **both** closed children to pass, aborting on a failed depth limit. The [recorded output](check.txt) is a successful traversal. The inequalities follow by coverage, including the entire right-angle edge. The optional numerical probe is independent of the interval bounds and is not needed for the proof.

In particular, returning to the open range of $r$ in the problem,

$$
 x_P>x_* e^{r/2048}>x_*+r/4096 .
$$

Since $x_H-x_M=rJ/2$ and $J\le\pi/2$, this gives the scale-free strengthening, in the chosen orientation,

$$
 \frac{x_P-x_M}{x_H-x_M}>\frac12+\frac1{1024\pi}.
$$

The strict distance comparison follows. No assertion for acute scalene triangles is needed.
