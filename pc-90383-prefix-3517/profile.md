# The continuum minimizer and evaluation to arbitrary accuracy

Use the notation of [the main proof](proof.md). In this part the cumulative fraction is sometimes evaluated at a level rather than a position.

## 1. Existence and regularity

The derivative cost lies between one half and one times $\int u'^2/x$, by $B/2\le\Phi\le B$ and Tonelli. A function equal to 1 up to 1 then decreasing linearly to zero at 2 has $J<2$. On a bounded-cost sequence the weighted derivative bound gives uniform continuity on compact sets, including zero. Extract local uniform convergence and weak derivative convergence on compact intervals. Both arguments of $\Phi$ are lower semicontinuous under this convergence, using finite intervals first. Monotonicity and Fatou give a minimizer.

Absolute value and truncation to $[0,1]$ do not increase the cost. For a minimizer so chosen, compactly supported variations inside $(0,\infty)$ give, with $p=-w u'$,
$$
 p'=-u,\qquad
 w(x)=\int_x^\infty\frac{ds}{s^2(1+b(s))^2}+
 \gamma,\qquad
 \gamma=\int_0^\infty\frac{b(s)^2}{s^2(1+b(s))^2}\,ds. \tag{4}
$$
For $t=\infty$ the derivative term is simply quadratic with $w=1/x$. For finite $t>0$, (4) follows from the two partial derivatives of $\Phi$. Differentiation at the origin of integration is harmless since changes of the terminal mass enter multiplied by $O(B^2)$ there and $\int B/x^2<\infty$. The case $t=0$ is impossible. We have $1/(2x)\le w\le1/x+\gamma$ since $(1+b^2)/(1+b)^2\ge1/2$ on the tail.

The function $p$ is nonincreasing, tends to zero by $\int p^2/w<\infty$ and boundedness of $w$ far out, and is nonnegative. Thus $u$ decreases to zero. Neither $u$ nor $p$ can vanish at a finite positive point, by uniqueness of the linear system with its given positive continuous $w$. This also shows that every original minimizer is positive, since its absolute value is positive and the boundary value is one. Integration of $(pu)'=-u^2-wu'^2$ gives $p(0)=I$ by Tonelli and homogeneity of $\Phi$. In particular $p(0)\le2$. If $t=\infty$, $p''=xp$ gives exponential decay on $x\ge1$ by comparison with $2e^{-(x-1)}$, contradicting $t=\infty$. The comparison uses the maximum principle for the difference with zero limit at infinity.

By $1=2\int u v$ we have $t\ge1/8$. Thus $\gamma\le I/(2t)\le8$ since $b/(1+b)\le1/2$. On $x\ge1$, $p''=p/w\ge p/9$. The same comparison gives
$$
 0<v\le2xp,\qquad p(x)\le 2e^{-(x-1)/3}\quad (x\ge1),\qquad
 |v'|\le2x u+4p .
 \tag{5}
$$
Here the first and last bounds hold for all $x>0$. In particular $u(x)=\int_x^\infty v$ and the functions $u,v,v'$ have exponential tails with polynomial factors. At zero $b=O(x^3)$ and $w=1/x+O(1)$ by (4). Thus $v(x)/x\to I>0$. Equations (4) with $b'=v^2/t$ and $w'=-1/(x^2(1+b)^2)$ form an analytic system away from zero.

## 2. A strict convexity argument in inverse coordinates

For each minimizing profile let $X(y)$ be the inverse of $y=1-u(x)$, $0<y<1$. Put $d=X'>0$ and $B(y)=\int_0^y 1/d$, so $B(1)=t$. Write $H(y)=\Phi(B(y),t)$. In these coordinates
$$
 J=\int_0^1(1-y)^2d\,dy + G,\qquad G=\int_0^1\frac{H'(y)}{X(y)}\,dy,
 \qquad H'=\frac1{d(1+B/t)^2}.
$$
This uses integration by parts with $H/X$ zero at both ends. Interpolate two inverse slopes $d$ linearly. The intermediate inverses still range from zero to infinity. All displayed costs are finite since on either half of the interpolation $d,X$ dominate half their values at the closer endpoint and $\int 1/(dX)$ there is finite. This also gives continuity at the endpoints by domination. At an interior parameter vary $d$ to $d(1+\epsilon h)$ along the line. The relative variation $h$ is bounded, as is $K_0=\delta X/X$. These bounds justify two differentiations under the integrals by comparison with the same integrable functions.

Use $s=B(y)/t$ as integration variable at the current parameter, **after** calculating variations at fixed $y$. Regard $h$ as a function of $s$ and write
$$
 C=\int_0^1 h,\quad H_b^0=\int_0^b h,\quad D_b=H_b^0-bC,\quad
 A_b=\int_0^b h^2,\quad T_0=A_1.
$$
Write $H_2$ for the coefficient of $\epsilon^2$, without a factor of two. From $1/(1+\epsilon h)=1-\epsilon h+\epsilon^2h^2+\cdots$, at $b=B(y)/t$ one gets
$$
 H_2/t=\frac{A_b+b^2 T_0}{(1+b)^2}-\frac{D_b^2}{(1+b)^3},
 \qquad \delta H'/H'=-h(b)+2D_b/(1+b).
$$
In $G_2$, integration by parts on $H_2'/X$ gives $\int H_2 d/X^2$ since $|H_2|\lesssim H$. The remaining terms have integrand $(H'/X)[K_0^2+K_0(h-2D_b/(1+b))]$. Completing the square and using $1/X(y)=\int_y^1 d(z)/X(z)^2\,dz$ gives
$$
 G_2\ge \frac t4\int_0^1\frac{d}{X^2}\,\mathcal Q(B/t)\,dy,\qquad
 \mathcal Q(b)=4\frac{A_b+b^2 T_0}{(1+b)^2}-4\frac{D_b^2}{(1+b)^3}
 -\int_0^b\left(\frac{h(s)}{1+s}-\frac{2D_s}{(1+s)^2}\right)^2ds .
 \tag{6}
$$

### The prefix inequality

For $0<b<1$ we prove $\mathcal Q(b)>0$ for nonzero $h$ in $L^2(0,1)$. Put $k=1+b$. Integrate the cross term using $D'=h-C$. This gives
$$
 \mathcal Q=\frac{4(A_b+b^2T_0)}{k^2}-\frac{2D_b^2}{k^3}
 -\int_0^b\frac{h^2}{(1+s)^2}ds
 +2\int_0^b\frac{D_s^2}{(1+s)^4}ds+4C\int_0^b\frac{D_s}{(1+s)^3}ds .
$$
For $b\ge1/2$, $D_s^2\le s(1-s)(T_0-C^2)$ by centering the indicator. Use $|C|\sqrt{T_0-C^2}\le T_0/2$ and substitute $z=s/(1+s)$ in the final integral. With $r=b/k$ this gives
$$
 \mathcal Q/T_0\ge 4r^2-2r(1-2r)(1-r)-4r^{3/2}/3>0 .
$$
Indeed $\int_0^r\sqrt{z(1-2z)}\,dz\le 2r^{3/2}/3$, and the displayed lower bound divided by $r$ is positive at $1/3$ and increasing up to $1/2$.

For $0<b\le1/2$ use the correction by Xinglang Zhang and Zhiqing Cui in [review #3529](https://github.com/OpenRSI-Foundation/physics-commons/issues/3529). Write $H=H_b^0$. Fubini gives
$$
 4C\int_0^b\frac{D_s}{(1+s)^3}ds
 = 2C\int_0^b\frac{h(s)}{(1+s)^2}ds-\frac{2CH+2b^2 C^2}{k^2}.
$$
Use $T_0\ge A_b+(C-H)^2/(1-b)$ and discard the nonnegative integral in $D_s^2$. In the expansion the two terms quadratic in $H$ are $4b^2H^2/((1-b)k^2)$ and $-2H^2/k^3$. Drop the first and bound the second below by $-2bA_b/k^3$. Also $-\int_0^b h^2/(1+s)^2\ge -A_b$. Collecting the constant, mixed and square terms gives
$$
 \mathcal Q\ge M_* A_b+2C\int_0^b R(s)h(s)\,ds+b^3 N C^2,
$$
where
$$
 M_*=\frac{4(1+b^2)}{k^2}-1-\frac{2b}{k^3},\quad
 N=\frac4{(1-b)k^2}+\frac2{k^3},\qquad
 R(s)=(1+s)^{-2}+(b-1)/k^3-\frac{4b^2}{(1-b)k^2}.
$$
The old coefficient exceeded this one by $4b^3/((1-b)k^2)$. The upper estimate on $H^2$ could not be used to increase its positive contribution.

$R$ is decreasing. For $s=0,b$ the quantities $[(1-b)k^3]^2(M_*N-R(s)^2/b^2)$ are polynomials of degree at most six in $b$ (the numerator of $R(s)$ contains $b$). Set $b=z/(1+2z)$ and multiply by $(1+2z)^6$. In ascending order the coefficients are respectively
$$
 (2,46,367,1380,2612,2318,699),\qquad
 (14,174,884,2320,3234,2146,444).
$$
All are positive. At $b=1/2$ take the leading coefficient divided by $64$. Consequently $N>0$ and $M_*N>\|R\|_\infty^2/b^2$. Since $|\int_0^b Rh|\le\|R\|_\infty\sqrt{bA_b}$, the resulting two-variable quadratic form in $\sqrt{A_b},|C|$ has positive determinant $b^3 M_* N-b\|R\|_\infty^2$. This proves strict positivity unless $A_b=C^2=0$. In that case (6) gives $4b^2 T_0/k^2>0$.

Thus $G$ is strictly convex along any nontrivial such line. The other term is linear. Two different minimizers would give an admissible profile of strictly smaller cost. This proves uniqueness.

## 3. Effective evaluation without a matrix-size limit

Here is one terminating, though potentially slow, enclosure procedure. It uses compact search, not an assumption about convergence of a numerical shooting method.

Enclose $u,p,w,b$ on each interval $[1/j,j]$, $j\ge2$, and $t$ in a bounded interval. Use $0\le u\le1$, (5), $p\le2$, $1/(2x)\le w\le1/x+8$, $0\le b\le1$ and $1/8\le t\le\int [4x\min(1,e^{-(x-1)/3})]^2dx$. Impose $v=p/w$, $u'=-v$, $p'=-u$, $b'=v^2/t$, and the formula for $w'$ above in integral form. Require $u(x)=1-\int_0^x v$, $tb(x)=\int_0^x v^2$, $t=\int v^2$ and (4), with integrals over the whole half-line where indicated. In bounding the tails of (4), the $s^{-2}$ weights suffice at infinity, and $b(s)\le128s^3/3$ suffices at zero. Enforce $u\le\int_x^\infty 4s\min(1,e^{-(s-1)/3})\,ds$.

To exclude stationary points with higher cost require $J\le J(f)$ successively for all rational polygonal trials $f$ equal to 1 near zero and zero near infinity. Their costs are computable by ordinary quadrature. Their infimum is $I$ by cutting off the actual minimizer using (5) and $v=O(x)$ at zero, then interpolating on the remaining compact interval. Weighted squared derivative convergence controls the cumulative integral by Tonelli and the terminal masses converge. The same bounds give uniform effective cost tails for the search, using $B(x)=O(x^3)$ at zero.

More explicitly use mesh boxes for the four functions on $[1/j,j]$. Derivative bounds there follow directly from the stated equations and bounds. Choose mesh and value widths tending to zero fast enough that the interval errors in the first $j$ compact integral tests are below $1/j$, in addition to the explicit endpoint tails. This is possible by the elementary Lipschitz bounds on each compact interval with $w,t$ bounded away from zero. Use all pairs among the first $j$ rational endpoints in that interval for the differential identities. For omitted endpoints of global integrals include the stated bounds. Retain boxes unless an equality or one of the first $j$ cost comparisons is strictly excluded. Include the derivative bounds by rejecting grid values violating their pairwise Lipschitz inequalities with interval allowance. Every exact minimizer survives. Any sequence of retained boxes as $j\to\infty$ has a subsequence converging locally uniformly by these bounds and diagonal extraction, with scalar $t$ convergent. Its limit satisfies all tests and therefore is the unique minimizing profile. Piecewise linear representatives of the grid boxes suffice for this compactness argument.

In (1) it suffices to search $0\le a\le1024$ since $\int\sqrt c\le 2\int p\le16$ and the derivative is negative above that range. For the integral use the bound $2\sqrt{ac}$ on the omitted tails with $\sqrt c\le 2p$. Restricting the integer minimum to $k\le K_0$ costs at most $a/K_0$ pointwise by testing $K_0$ when an omitted integer wins. For clarity, here $K_0$ is an integer cutoff unrelated to the variation in (6). The integrand is 1-Lipschitz in $a$. Thus on a fixed truncated interval, a finite integer cutoff and a finite grid in $a$ give any prescribed auxiliary precision. Evaluate over all retained boxes, increase $j$ and stop when the total enclosing interval has the desired width. Uniqueness and the compactness argument ensure termination. This establishes arbitrary-accuracy evaluation of the coefficient.
