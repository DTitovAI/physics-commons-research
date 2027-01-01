# Failure of second Robin eigenvalue concavity on a convex trapezoid

Denis Titov · [PC-91714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91714)

**The answer is no.** Work in dimension two. Use $d$ for a taper parameter throughout. Put
$$
 0<d\le10^{-6},\quad e=d/10^6,\quad z=x-1/2,\quad h(x)=1+dz,
 \qquad \Omega_d=\{(x,y):0<x<1,\ 0<y< e h(x)\}.
$$
For example take $d=10^{-6}$ and $e=10^{-12}$. These are nondegenerate bounded open convex planar trapezoids. Let $\lambda_j(a)$ be the eigenvalues, in increasing order counting multiplicity, of the form
$\int_{\Omega_d}|\nabla u|^2+a\int_{\partial\Omega_d}|u|^2$ on $H^1(\Omega_d)$. Then
$$
 \boxed{\quad
 \frac{\lambda_2(1/4000000)+\lambda_2(3/4000000)}{2}
 -\lambda_2(1/2000000)>\frac1{2000}.\quad} \tag{1}
$$
This disproves [Laugesen's Conjecture C, §II](https://arxiv.org/pdf/1905.07658#page=7), also posed in the [Oberwolfach report, p. 2099](https://publications.mfo.de/bitstream/handle/mfo/4070/OWR_2023_36.pdf?isAllowed=y&sequence=4#page=83). It answers the [question proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17975). Laugesen’s Theorem 2.3 proves concavity on rectangular boxes. The conjecture about the **ratio** studied by [Dai and Sun](https://arxiv.org/abs/2609.23544) concerns a different observable. [Ognibene, Theorem 1.1](https://arxiv.org/abs/2407.19505) gives large-parameter asymptotics for fixed domains. Our three finite parameters are in a different regime.

The narrow direction costs a large gradient energy. After a common affine shift in stiffness the slight taper leaves a linear potential along the long axis. The coupling of the second interval mode to the constant mode makes its quadratic correction positive. We bound the competing modes and both traces on the actual polygon. No limiting shape is used in (1).

## 1. An interval estimate

On $(0,1)$ with Neumann conditions let $H_t=-\partial_x^2+tV$, where $V=-z$. Write $\nu(t)$ for the second ordered eigenvalue, $0\le t\le3/2$. We prove
$$
 \nu(t)=\pi^2+b t^2+\rho(t),\qquad
 b>3/500,\qquad |\rho(t)|\le t^4/5000. \tag{2}
$$
Throughout, $9<\pi^2<10$. Use the Neumann basis $\phi_0=1$ and $\phi_j=\sqrt2\cos(j\pi x)$ for $j\ge1$. Set $\phi=\phi_1$, $Q=I-|\phi\rangle\langle\phi|$, $w=V\phi\perp\phi$ by reflection. Elementary integration gives
$$
 w_0^2=|\langle 1,w\rangle|^2=8/\pi^4> 2/25,\qquad
 \|w\|^2=1/12+1/(2\pi^2)<7/50.
$$
Since $\|V\|\le1/2$, min–max locates every ordered eigenvalue within $t/2$ of its unperturbed value. In particular $8<\nu(t)<11$. Put $\Delta=\nu(t)-\pi^2$. On $Q L^2$ let
$$
 R_0=(\pi^2-QH_0Q)^{-1},\quad B=tQVQ-\Delta I,\quad
 R=(\nu(t)-QH_tQ)^{-1}=(R_0^{-1}-B)^{-1}.
$$
The bounds $\|R_0\|<1/9$ and $\|B\|\le t$ imply $\|R\|\le 1/(9-t)\le 2/15$. In particular an eigenfunction at $\nu(t)$ has nonzero component along $\phi$. Solving its complementary equation and substituting into the $\phi$ equation gives
$$
 \Delta=t^2\langle w,Rw\rangle,\qquad |\Delta|< t^2/50 \quad(t>0).
$$
The leading coefficient is $b=\langle w,R_0 w\rangle$. The terms with $j\ge2$ have denominators at most $-3\pi^2$, so
$$
 b\ge \frac{w_0^2}{\pi^2}-\frac{\|w\|^2-w_0^2}{3\pi^2}
 >\frac{4(2/25)-7/50}{30}=\frac{3}{500}.
$$
For the remainder use the exact expansion
$$
 R=R_0+R_0BR_0+R_0BRBR_0 .
$$
The function $R_0 w$ is even about $1/2$, hence its quadratic form against $V$ is zero. Only $-\Delta I$ contributes to the middle term between $w$'s. Now $\|B\|\le(53/100)t$ from the improved bound on $\Delta$, so
$$
 |\Delta-bt^2|\le
 \frac{7/50}{81}\left(\frac1{50}+\frac{2}{15}(53/100)^2\right)t^4
 < t^4/5000\quad(t>0).
$$
This proves (2), including the immediate case $t=0$.

An independent way to check the sign and normalization of $b$ is to solve the auxiliary interval equation explicitly. Set
$$
 A=-1/(4\pi),\quad C=A/\pi,\quad B_*=-A/4-C/\pi,\qquad
 f=\sqrt2\big[(Az^2+B_*)\sin(\pi x)+Cz\cos(\pi x)\big].
$$
This function is even about the midpoint, satisfies $f'(0)=f'(1)=0$ and $f''+\pi^2 f=w$. Thus $f=R_0w$. Using
$\int_0^1 z\sin(2\pi x)\,dx=-1/(2\pi)$ and
$\int_0^1 z^3\sin(2\pi x)\,dx=-1/(8\pi)+3/(4\pi^3)$
in $\langle w,f\rangle$ gives the exact value
$$
 b=\frac{1}{48\pi^2}+\frac{7}{16\pi^4}.
$$

## 2. A comparison on the finite trapezoid

Use $a=t e/(2d)=t/2000000$ and $0<t\le3/2$. We prove the absolute error estimate
$$
 \left|\lambda_2(a)-t/d-\nu(t)\right|<1/10000. \tag{3}
$$
Use $(x,r)\in(0,1)^2$ and set $v(x,r)=u(x,eh(x)r)$. For each fixed $d>0$ this is a bi-Lipschitz change of variables. Divide both forms by $e$. The mass is $M=\int h|v|^2$. Subtract $(t/d)M$ from the energy. With square integrals understood on the unit square and $v_j(x)=v(x,j)$ the shifted form is
$$
\begin{aligned}
 F(v)={}&\int h|v_x-rd v_r/h|^2+\int\frac{|v_r|^2}{e^2 h}
       -t\int z|v|^2\\
 &+\frac{t}{2d}\left[\int_0^1(|v_0|^2+|v_1|^2)\,dx-2\int |v|^2\right]\\
 &+\frac{t}{2d}(\sqrt{1+e^2d^2}-1)\int_0^1|v_1|^2\,dx
   +a\sum_{i=0,1}h(i)\int_0^1 |v(i,r)|^2\,dr .
\end{aligned} \tag{4}
$$
In particular the two short sides have the same physical stiffness as the long sides. The second value of $F/M$ is exactly $\lambda_2(a)-t/d$.

**Lower bound.** In this paragraph norms without weights are on the square. The difference of the integral on either horizontal edge and the square integral of $|v|^2$ has absolute value at most $2\|v\|\|v_r\|$, by integrating $\partial_r|v|^2$ and Cauchy–Schwarz. The whole bracket with its coefficient therefore costs at most
$$
 \frac{2t}{d}\|v\|\|v_r\|
 \le\frac{\|v_r\|^2}{4e^2}+4t^2(e/d)^2\|v\|^2 .
$$
The cross term in the first square costs at most $d(\|v_x\|^2+\|v_r\|^2)$. Use $1-d\le h\le1+d$ and $1/(1+d)-de^2-1/4>1/4$, dropping the last two nonnegative terms of (4). Thus
$$
 F(v)\ge (1-2d)\|v_x\|^2+\frac{\|v_r\|^2}{4e^2}
 -t\int z|v|^2-4t^2(e/d)^2\|v\|^2. \tag{5}
$$

Impose one linear constraint: $\bar v(x)=\int_0^1 v(x,r)\,dr$ is orthogonal in ordinary $L^2(0,1)$ to an interval ground state of $H_t$. This gives a codimension-one trial space for the lower min–max bound, also for mass $M$. The first three terms on the right of (5) split orthogonally into the mean and $v-\bar v$. On the mean they are at least
$[(1-2d)\nu(t)-dt]\|\bar v\|^2$, by separating out $(1-2d)H_t$ and using $|z|\le1/2$. On the remainder the vertical Neumann Poincaré bound gives at least
$[\pi^2/(4e^2)-t/2]\|v-\bar v\|^2$, with coefficient greater than 11. Hence the shifted second value is at least
$$
 \frac{(1-2d)\nu(t)-dt-4t^2(e/d)^2}{1+d}
 >\nu(t)-1/10000.
$$
The numerator is positive, and the loss is bounded by $33d+dt+4t^2(e/d)^2$.

**Upper bound.** Take the two-dimensional space of functions $v(x,r)=f(x)$ spanned by the first two interval eigenfunctions of $H_t$. Normalize $\|f\|_2=1$. Then $\|f'\|^2\le\nu(t)+t/2<12$ and
$$
 |f(0)|^2+|f(1)|^2\le 2+4\|f'\|<16.
$$
The bracket in (4) vanishes, the first term differs from $\|f'\|^2$ by at most $12d$, and the slope correction is at most $te^2d/4$. Since $M\ge1-d$, the upper min–max bound is
$$
 \frac{\nu(t)+12d+te^2d/4+16a(1+d)}{1-d}
 <\nu(t)+1/10000 .
$$

Indeed $a=t/(2\cdot10^6)$, so the two short sides together contribute at most $12\cdot10^{-6}(1+d)$ in the numerator. This completes (3). Both min–max arguments apply directly to the ordered eigenvalue, with no assumption on the simplicity of the trapezoid modes.

## 3. Strict midpoint inequality

Take $t=1/2,1,3/2$. In the endpoint average minus midpoint, both $t/d$ and $\pi^2$ cancel. The squared arguments contribute $b/4$. Equations (2) and (3) yield a lower bound strictly greater than
$$
 \frac{3}{2000}
 -\frac{1+((1/2)^4+(3/2)^4)/2}{5000}
 -\frac{2}{10000}
 =\frac{47}{80000}>\frac{1}{2000}.
$$
This proves (1) on a single fixed domain at three strictly positive stiffnesses. Only a planar example is needed for the universal question. In particular no conclusion about any given symmetric domain follows. The [rational check](check.py) reproduces the bounds using standard-library fractions, without numerical eigenvalue approximations.
