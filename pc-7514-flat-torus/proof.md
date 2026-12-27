# Certified finite-list approximations to the sharp logarithmic Sobolev constant of a flat torus

## 1. Partial result

Arbitrary-precision enclosures for computable metric data. Evaluating the general construction at a useful resolution remains impractical. The general list gives no new evaluated numerical interval for a particular torus. The special half-gap branch and the small triangular check are separate from that enumeration.

Let $B$ have as columns a basis of the period lattice. Use coordinates $x$ modulo $\mathbb Z^n$ with normalized volume and set
$$
 A=(B^TB)^{-1},\qquad E_A(f)=\int(\nabla f)^TA\nabla f,\qquad
 C(A)=\sup_{E_A(f)>0}\frac{\operatorname{Ent}(f^2)}{E_A(f)}.
$$
Here $\operatorname{Ent}(g)=\mathbb E[g\log g]-(\mathbb E g)\log\mathbb E g$ with $0\log0=0$ on any probability space. The required value is $1/C(A)$. We give an exact limit of **finite lists** in the entries of the metric, with an a priori error tending to zero. Section 6 gives a closed branch including nonrectangular examples.

Use any finite decomposition
$$
 A=\sum_{j=1}^J a_j v_jv_j^T,\qquad
 a_j>0,\qquad v_j\in\mathbb Z^n,
$$
including each coordinate unit vector at least twice, with total coefficient on each axis at least $w>0$. Write $W=\sum_j a_j$ and $L=\sum_j\|v_j\|_1$. Such data always exist. Choose rational $w>0$ with $A-2wI>0$. Approximate a square root factor of $A-2wI$ by a rational matrix $R$ until $H=A-RR^T$ has $H_{ii}>w+\sum_{k\ne i}|H_{ik}|$. Clearing denominators in each column realizes $RR^T$. Use the two directions $e_i\pm e_k$ with weights $(\sqrt{H_{ik}^2+\epsilon^2}\pm H_{ik})/2$ for $i<k$, where a sufficiently small rational $\epsilon>0$ keeps the residual diagonal entries above $w$. Split those entries into two equal parts. This uses only strict tests and permits effective input by arbitrarily accurate metric enclosures.

For each integer $m\ge2$ use the uniform grid $G=(\mathbb Z/m\mathbb Z)^n$, $N=m^n$. Put
$$
 D(u)=m^2\sum_j a_j\,\mathbb E_z |u(z+v_j)-u(z)|^2,\qquad
 g=4m^2\min_{k\in G\setminus\{0\}}\sum_j a_j\sin^2(\pi k\cdot v_j/m).
$$
With $K=m^{n+8}$ form the finite maximum
$$
 M_m=\max\left(\{2/g\}\cup
 \left\{\frac{\operatorname{Ent}(u^2)}{D(u)}:
 u\in\{0,1,\ldots,K\}^{G},\ \max u=K,\ \min u<K\right\}\right).
$$
Define
$$
 T_m=\frac{L^2(3+\log N)}{wm^2},\qquad
 R_m=\max\left\{\frac{-2\log(1-m^{-2})}{g},
 \frac{nN m^3}{wK}\left(2(1+\log N)+4m^2W\frac{3+\log N}{g}\right)\right\}.
$$

**Theorem.** For every such lattice,
$$
 \max\left\{\frac1{2\pi^2 A_{11}},\ M_m-T_m\right\}
 \ \le\ C(A)\ \le\
 \min\left\{\frac1{2\pi^2 w},\ M_m+R_m+\frac1{2\pi^2 w m^2}\right\}.
 \tag{1}
$$
Consequently
$$
 \boxed{\displaystyle \alpha(T)=\lim_{m\to\infty}\frac1{M_m}}.
$$
Invert the endpoints of (1) in reverse order for a certified interval. For fixed data its width is $O((1+\log m)/m^2)$ since $g\ge16w$ as shown below. For example, the dyadic differences of the reciprocals starting at $m=2$ give an absolutely convergent series. All entries involve finite sums, elementary functions, integer ranges and extrema of finite lists. The list can be very large. No efficiency or finite elementary closed form in all metrics is claimed.

**Scale check.** In dimension two with $m=1000$, $N=10^6$ and $K=10^{30}$. Even fixing one entry to $K$ and a second to zero leaves $(K+1)^{N-2}$ choices. This gives more than $10^{29999940}$ arrays before any symmetry reduction.

## 2. Continuous and discrete preliminaries

Use the sharp circle inequality with unit period, $\operatorname{Ent}(h^2)\le(2\pi^2)^{-1}\int|h'|^2$, as in [Chen, Liu and Saloff-Coste, example E2](https://doi.org/10.5802/afst.1183) after scaling. It tensorizes by the conditional entropy identity
$$
 \operatorname{Ent}(Y)=\mathbb E\operatorname{Ent}(Y\mid X)+
 \operatorname{Ent}(\mathbb E[Y\mid X])
$$
and the derivative bound for a fibre $L^2$ norm by the norm of the derivative. Thus $A\ge wI$ gives the first upper bound. Expanding about $1$ with $1+s h$, $\mathbb E h=0$, gives entropy $2s^2\mathbb E h^2+O(s^3)$ for bounded $h$. With $h=\cos(2\pi x_1)$ this proves the first lower bound. Smooth tests suffice for upper bounds by periodic smooth approximation in $H^1$, a subsequence converging almost everywhere and lower semicontinuity of entropy (the integrand is bounded below and second moments converge).

Let $C_m$ be the supremum of $\operatorname{Ent}(u^2)/D(u)$ over nonconstant real grid arrays. Absolute values preserve entropy and decrease energy, so nonnegative arrays suffice, with entropy zero if the modulus is constant. Discrete characters diagonalize $D$, giving the positive gap $g$ above and $g\ge4m^2w\sin^2(\pi/m)\ge16w$. The same small-variation expansion on a real first mode gives $2/g\le C_m$.

For $0\le s\le\sqrt N$ set $h(s)=s^2\log s^2$. Since $h''(s)=4\log s+6$ off zero, $h(s)-(3+\log N)s^2$ is concave, also at zero by continuity. Hence for any $Y$ in this range
$$
 \mathbb E h(Y)-h(\mathbb E Y)\le(3+\log N)\operatorname{Var}(Y). \tag{2}
$$
Normalize $\mathbb E u^2=1$ and take $Y=u$. Then $h(\mathbb E u)\le0$, giving $C_m\le(3+\log N)/g$.

## 3. From continuum to grid

For smooth $f$, decompose the uniform point as $(Z+y)/m$ with independent uniform $Z\in G$ and $y$ in the unit cube. At fixed $y$ take the array $u_y(z)=f((z+y)/m)$. Its entropy contribution is bounded by $C_m\mathbb E_y D(u_y)\le C_m E_A(f)$ by integrating along each translated segment and applying Cauchy–Schwarz. The remaining term is the entropy of $q(y)^2=\mathbb E_z u_y(z)^2$. Here $q$ is periodic because a unit translation permutes the grid. For each $v_j$,
$$
 |\partial_{v_j}q(y)|^2\le m^{-2}\mathbb E_z |(\partial_{v_j} f)((z+y)/m)|^2
$$
almost everywhere by the norm bound, including the zero set by regularization. Thus $C(A)\le C_m+(2\pi^2wm^2)^{-1}$.

## 4. From grid to continuum

Fix $u\ge0$ with $\mathbb E u^2=1$. Let $Z$ be uniform on $G$, and independently let $t_1,\dots,t_J$ be independent uniforms on $[0,1]$. Define on the torus
$$
 X=\frac{Z+\sum_j t_jv_j}{m},\qquad
 X_{-j}=\frac{Z+\sum_{i\ne j}t_iv_i}{m}.
$$
Both $X$ and every $X_{-j}$ are uniform. Indeed one complete set of axis segments together with $Z$ already gives uniform measure, and the remaining shifts are independent. This is the reason for duplicating axes.

Set $f(X)=\mathbb E[u(Z)\mid X]$. Its weak directional derivative, as a function of $x$, is
$$
 \partial_{v_j} f(x)=m\,\mathbb E[u(Z)-u(Z-v_j)\mid X_{-j}=x].
$$
In fact integrating $f\partial_{v_j}\varphi$ against a smooth periodic test function means averaging $u(Z)\partial_{v_j}\varphi(X)$. Integrate in $t_j$ and shift $Z$ at the upper endpoint to get $m\mathbb E[(u(Z-v_j)-u(Z))\varphi(X_{-j})]$. Jensen's inequality now gives $f\in H^1$ and $E_A(f)\le D(u)$.

The conditional variance satisfies
$$
 \mathbb E\operatorname{Var}(u(Z)\mid X)
 \le\mathbb E|u(Z)-u(\lfloor mX\rfloor)|^2
 \le\frac{L^2}{wm^2}D(u).
$$
Indeed, modulo $m$, the grid displacement is $\lfloor\sum_j t_jv_j\rfloor$. Each coordinate has absolute value at most the sum of the absolute corresponding integer components, even for negative entries. Conditional on all $t_j$, the displacement is fixed and independent of the uniform starting point. Join by at most $L$ axis steps, apply Cauchy–Schwarz along the path and average over $Z$. Each step costs at most $D(u)/(wm^2)$ in mean square.

Apply (2) conditionally and use $\int f^2\le1$ to obtain
$$
 \operatorname{Ent}(u^2)\le \int h(f)+T_m D(u)
 \le\operatorname{Ent}(f^2)+T_m D(u)\le (C(A)+T_m)D(u).
$$
This proves $C_m-T_m\le C(A)$, including the possibility of a constant interpolant.

## 5. Removing the last continuous optimization

We prove $M_m\le C_m\le M_m+R_m$. The lower bound follows from Section 2. By homogeneity set $\max u=1$ and write $d=1-\min u$.

* If $0<d<m^{-2}$, put $b=\mathbb E u$. The expectation of $s^2\log(s^2/b^2)-s^2+b^2$ at $s=u$ dominates $\operatorname{Ent}(u^2)$ by the scalar inequality $z\log z-z+1\ge0$. The integrand and its derivative vanish at $b$ and its second derivative is at most $4-4\log(1-m^{-2})$ on $[1-d,1]$. Taylor's inequality and the grid gap bound the quotient by $(2-2\log(1-m^{-2}))/g$.
* If $d\ge m^{-2}$, a simple axis path of length at most $nm$ from a minimum to a maximum gives $D(u)\ge wm^2d^2/(Nnm)\ge w/(nNm^3)$. Round entries down to multiples of $1/K$, retaining the maximum, to get $v$. The energy changes by at most $4m^2 W/K$. Along the connecting line of arrays $s$, the second moment $b_s=\mathbb E s^2$ is in $[1/N,1]$. The entropy gradient has components $2s_i\log(s_i^2/b_s)/N$, interpreted continuously at zero. Their absolute sum is at most $2(1+\log N)$ since $-2r\log r\le2/e$ on $[0,1]$. Thus
$$
 \operatorname{Ent}(u^2)\le M_m D(u)+
 \frac{2(1+\log N)+4m^2 W(3+\log N)/g}{K},
$$
using the bound on $C_m$ from Section 2. Dividing by the energy proves the second branch of $R_m$.

This completes (1). For computable input, choose $m$ using the explicit width bound $(2\pi^2 A_{11})^2(T_m+R_m+1/(2\pi^2wm^2))$ with $g$ replaced by $16w$ in $R_m$. Leave a strict margin for evaluation. Finite interval enclosures of the elementary terms and of the maximum can be refined to any tolerance without deciding ties. All nonconstant list energies have positive lower bounds from axis paths. This gives a terminating evaluation at any requested positive precision.

## 6. A closed branch and a transition

Write $A$ in blocks with top left entry $a>0$, first column $(a,r)^T$ in block notation, lower block $H$, and $S=H-rr^T/a$. If $S\ge aI$, then
$$
 \alpha(T)=2\pi^2 a.
$$
Indeed split entropy over $x_1$ and the transverse fibre. The fibre term costs at most $(2\pi^2 a)^{-1}$ times the $S$ energy in the transverse variables by tensorization. For the remaining term set $q(x_1)=\|f(x_1,\cdot)\|_2$. Its derivative is bounded in modulus by the fibre norm of $(\partial_1+(r/a)\cdot\nabla')f$, since the integral of $f\nabla'f$ over a periodic fibre is zero. The circle inequality, followed by completing the square in $A$, proves the upper bound on $C(A)$. The first-coordinate mode achieves the matching limiting quotient.

For instance in two dimensions take
$$
 A_h=\begin{pmatrix}1&-1/2\\-1/2&1/4+h\end{pmatrix},\qquad h\ge3/4.
$$
The first gap is $4\pi^2$ since $(p-q/2)^2+hq^2\ge1$ for every nonzero integer pair. For $h\ge1$ the shortest dual pair is uniquely $\pm(1,0)$ and an orthogonal integer complement would have second coordinate even. Thus there is no orthogonal lattice basis (an orthogonal dual basis would have to contain a shortest vector). Yet $\alpha=2\pi^2$ on this whole branch.

At $h=3/4$, in angular coordinates the matrix is the one in [Colbrook, Sections 1–3](https://raw.githubusercontent.com/MColbrook/AIM/main/research/solutions/1019-flat-torus-log-sobolev/aim1019.pdf). His trial gives $\alpha(A_{3/4})/(4\pi^2)\le1296/2669$. Since $A_h\le (4h/3) A_{3/4}$, the half-gap identity fails for $3/4\le h<2669/3456$. Moreover $\alpha(A_h)$ is increasing in the weak sense and concave as an infimum of affine energy quotients, hence continuous for $h>0$. The half-gap regime on $[3/4,\infty)$ is a closed ray starting at some $h_*\in[2669/3456,1]$. The formula (1) gives the value throughout. The next section records an independent certificate for an already available bound.

## 7. Independent confirmation on the triangular torus

The triangular bound $\alpha/\lambda_1<237/500=0.474$ was obtained earlier in [AIM 1019, pull request 223 by gianmukhtar369-CV](https://github.com/MColbrook/AIM/pull/223) with the same three Fourier shells. Section 7 independently confirms that bound with different weights. No priority is claimed for the bound or for $h_*>0.83$. The earlier cosine weights $7/20,1/40,1/100$ correspond to exponential coefficients $(350,25,10)/2000$. Compare $(352,25,9)/2000$ below. Both use the same quadratic form and gap normalization. On each of these shells the sum of $j^2$ equals $2/3$ of the sum of $P(i,j)$ by direct enumeration. Thus for the earlier trial the quotient at $h=0.83$ is below $(237/500)(1+(2/3)(0.83-0.75))<1/2$ as well.

In angular coordinates define $P(i,j)=i^2-ij+j^2$ and take $f=1+z$ with
$$
 z=\sum_{k\in\{1,3,4\}} \frac{w_k}{2000}
     \sum_{P(i,j)=k} e^{\mathrm i(ix+jy)},\qquad
 (w_1,w_3,w_4)=(352,25,9).
$$
There are six modes per shell (the search in $[-4,4]^2$ suffices since $P\ge(i^2+j^2)/2$). The first shell sum is at least $-3$ by expanding $|1+e^{\mathrm i x}+e^{-\mathrm i y}|^2$. The other sums are at least $-6$. Thus $z\ge-\rho=-63/100$. Orthogonality gives
$$
 \mathbb E z=0,\qquad v=\mathbb E z^2=37383/200000,\qquad
 E_{A_h}(f)/(4\pi^2)=378309/2000000+(h-3/4)\,126103/1000000.
$$
Write $L_k$ for the constant Laurent coefficient of $z^k$. A lower bound for $\operatorname{Ent}(f^2)$ is
$$
 3v+\sum_{k=3}^{20}\frac{4(-1)^{k+1}L_k}{k(k-1)(k-2)}
 -\frac{4\rho^{21}}{21\cdot20\cdot19(1-\rho)}
 -v-\sum_{k=2}^{10}\frac{(-1)^kv^k}{k(k-1)}. \tag{4}
$$
Indeed the term of degree 20 ends a Taylor polynomial of $(1+z)^2\log((1+z)^2)$ whose linear term averages to zero. The remainder is nonnegative for $z\ge0$ by the sign of the 21st derivative, including when $z>1$. For $z\le0$ bound the absolute tail by the geometric estimate shown. For $(1+v)\log(1+v)$ the even truncation is an upper bound by the alternating series test.

[Exact arithmetic](check.py) gives (4) greater than $3991/10000$ by comparing integers. Therefore
$$
 \frac{\alpha(A_{3/4})}{4\pi^2}<\frac{474}{1000}<\frac{1296}{2669},
 \qquad h_*>83/100 .
$$
For the first inequality use $378309/2000000<0.474\cdot0.3991$. For the second assertion the trial ratio at $h=83/100$ is strictly below $1/2$. The trial gives an upper estimate. Its optimality is not assumed. The separate computation (1) of the exact constant needs no numerical test.
