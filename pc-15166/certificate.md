# Verification guide for the interval certificate

Use `python3 -I -B check.py` without optimization. The program is part of the [proof](proof.md). It needs no installed packages, input files, search service or random choices. [checks.txt](checks.txt) gives the complete expected output. The optional [crosscheck](crosscheck.py) uses a different arithmetic library on selected profiles.

## 1. Basic operations

The endpoints of `I` are integers in units $1/S$, $S=10^{22}$. The one-argument constructor takes an integer in ordinary units. Addition and subtraction are exact on this grid. Products take the extreme products with floor and ceiling. Division uses a positive reciprocal with the endpoint order reversed. Square roots use integer square root with one upper unit of slack. A test $a<b$ requires $\sup a<\inf b$. An interval multiplied by itself can have a negative lower endpoint when it contains zero. This is harmless overestimation.

Write $R(y)=\arctan(\sqrt y)/\sqrt y$ with $R(0)=1$. It is decreasing by the integral of $1/(1+y t^2)$ on $[0,1]$. The half-angle formula gives
$$
 R(y)=\frac{2}{1+\sqrt{1+y}}\,
 R\left(\frac{y}{(1+\sqrt{1+y})^2}\right).
$$
The code accumulates the prefactor and continues to upper argument at most $1/32$. The alternating series through $y^{16}/33$ has remainder in $[-32^{-17}/35,0]$, inside one grid unit. The endpoint computation of $\arctan(x)=x R(x^2)$ uses the upper squared argument for the lower value and conversely. Machin's identity gives $\pi$. Sine uses endpoint monotonicity up to $1.1$ and the Taylor polynomial through degree 25 with remainder at most $1.1^{27}/27!<1/S$. Cosine uses the positive square root and arcsine the tangent identity.

## 2. Orders and the original side

For $s_i=\sin^2 x_i$, the sum over unordered pairs of
$\sqrt{(U^2+s_i)/(1-s_i)}\sqrt{(U^2+s_j)/(1-s_j)}$ equals 1 by (1). It increases in each $s_i$ and in $U$. In `root` each radical is rounded down to the grid using integer square root. The products of lower and upper bounds determine which endpoint may be replaced. An uncertain sign terminates with the previously valid bracket. The initial bracket $[0,0.58]$ is valid on the tested domains. The lower endpoint need only give a lower bound of zero if a larger box includes a nonhyperbolic corner. The upper endpoint always gives sum greater than 1 since $3(0.58)^2>1$. The computed $a_i=\sqrt{(1-s_i)/(1+s_i/U^2)}$ increases in $U$ and decreases in $s_i$. The upper bound is intersected with $a_i\le1$. Both $v_I$ and $m_{ij}$ increase in every argument by their angular characterizations. This justifies evaluating their respective extrema at the corners.

An order interval $(n,m)$ in the program includes both endpoints and uses $m=0$ for no upper bound. Its image is enclosed between $\sin^2(\pi/m)$ (zero at infinity) and $\sin^2(\pi/n)$. The initial ranges in `run` are those of Section 7. Each split partitions the order list with stride 2 or 1 as applicable. The only discarded rectangles satisfy $\max n_2\le\min n_1$ in the three-distinct-order case. On a rectangle overlapping equality, a strict inequality between unequal actual orders may be used symbolically. The case of equal actual orders is handled by `repeated`. There the singleton is index 0 or 2, and the target has exactly one instance of the singleton. Excess width forces subdivision, never acceptance. The recursion depth guards are failure conditions.

## 3. Angular functions

The formulas
$$
 D_a(v)=\arctan(v/a),\qquad
 X_a(v)=\frac{v f(v)}a R\left(\frac{v^2}{1+v^2}\frac{1-a^2}{a^2}\right),
 \qquad p_a(v)=D_a'(v)=\frac{a}{a^2+v^2}
$$
extend smoothly to $a=1$. The formula for $X$ follows by taking the tangent of its defining arcsine. Its derivative is $f p_a$. Thus $X_a/D_a$ is the mean of $f$ on $[0,v]$ with density proportional to $p_a$. It decreases with $v$ and with $a$. For $a'>a$, $p_{a'}(z)/p_a(z)$ increases with $z$, and its covariance with the decreasing $f$ is nonpositive by integrating the product of the two differences over two copies of the interval. This proves the endpoint bounds used by `ratio`.

The quantity `loss` is $D_a(u)-X_a(u)=\int_0^u(1-f)p_a$. It increases with $u$. If $\inf a\ge\sup u$, the integrand decreases with $a$. Otherwise compare with $a_0=\inf a$ through $a_0/a\le p_a/p_{a_0}\le a/a_0$. These estimates only sharpen enclosures. For (14) the code writes
$$
 W_i=1+A_i+(M-1)B_i,\quad
 A_i=(d_i-X_i(U)+e_i)/X_i(U),\quad B_i=(d_i-g)/X_i(U).
$$
Solving the last linear equation for $M-1$ gives exactly `weights`. Every division checks positivity of the denominator.

## 4. Strict tangent comparisons

With $I$ different in orders from the target put
$$
 B_I(z)=\sum_{i\in I}\big(W_iX_i(z)-M D_i(z)\big)+(M-1)H .
$$
Then $B_I(U)=\sum_{i\in I}e_i$ and $B_I(v_I)=T_I(v_I)-H$. Its derivative is the sum of $(W_i f-M)p_{a_i}$, whose derivative is
$$
 p_{a_i}(z)\left[-W_i z f(z)^3-\frac{2z(W_i f(z)-M)}{a_i^2+z^2}\right].
$$
The direct Taylor bound in `tangent_ok` uses the interval hull of $U,v_I$ for the second derivative. A second test below removes the loss of precision in comparing two very close large orders.

For $I=011$ or $022$ in the nonmatching case, set $d=d_i$ along the interval between $d_1$ and $d_2$ at fixed $U$. The same bias $-E$ applies to both. Let
$$
 s=(1+U^2)\sin^2 d-U^2,\quad
 L(s)=\int_0^1(1-s t^2)^{-1/2}\,dt,\quad
 X(d)=\sin d\,L(s),\quad W(d)=\frac{g+M(d-g)-E}{X(d)} .
$$
Here $s$ ranges over the hull of the two squared sines. The integral gives $1/6\le L'(s)\le 1/(6(1-s)^{3/2})$, and $L(0)=1$. Thus
$$
 X'(d)=\cos d\,[L(s)+2(U^2+s)L'(s)],\qquad W'(d)=(M-W(d)X'(d))/X(d).
$$
The function `closepair` encloses the derivative $R_*$ in $d$ of
$(f(U)W(d)-M)\sin d\cos d/U$. Since $p_a(U)=\sin d\cos d/U$ and the sum of the three original derivative terms is zero by (14), the mean value theorem gives
$$
 B_I'(U)=R_*\Big(\sum_{i\in I}D_i(U)-H\Big)
        =-R_* (v_I-U)\sum_{i\in I}p_{a_i}(\xi)
$$
for intermediate arguments. In these two triples $B_I(U)=0$. Unequal orders imply $v_I\ne U$. After division by $(v_I-U)^2$ it suffices to prove $\tfrac12 B_I''-R_*\sum p_{a_i}<0$ with both derivative arguments enclosed in the full segment. Thus the limiting equality itself need never pass a strict test.

Two additional sufficient bounds are used. For $\Delta=v_I-U$ and $y_i=a_i/(a_i^2+Uv_I)$,
$$
 D_i(v_I)-D_i(U)=\Delta y_i R(\Delta^2y_i^2).
$$
In the integral of $B_I'$ use $f(U)$ and bound the correction above by
$$
 -\frac{\Delta^2}{2}\min(U,v_I) f(\max(U,v_I))^3\sum_{i\in I}W_i\inf p_{a_i},
$$
where the infimum is on the segment. This holds in either orientation since $f'=-z f^3$. Finally direct evaluation of $\sum W_iX_i(v_I)<H$ suffices whenever it separates. These alternatives all prove the same strict sign.

## 5. Between contacts

The subinterval tests are exactly those at the end of [Section 7](proof.md). The search begins at the lower enclosure of $v_I$, and for a transfer no earlier than the smallest lower enclosure of a corresponding $m_{ij}$. Below such a threshold that edge cannot receive. The angular upper bounds are monotone. In (11) a coefficient capped at 1 is only a proposed real value of $\mu$. Any such point is legitimate. An incoming deduction uses the upper endpoint of $K_{ij}$ and the first factor $\mu-1\le0$ reverses its sign. Repeated pairs occupy separate positions. The all-paired case and the tail beyond $3/4$ use the coefficient test.

## 6. Area slopes and the covering boundary calculation

In `large` the lower bounds for $U$ use monotonicity in (1). For $12\le n\le31$ in packing or $14\le n\le31$ in covering, subtract $D^0$ from the forward difference in (6). Put $x=\pi/n$, $y=\pi/(n+1)$, $c=\cos x$, $r=\sin y/\sin x$, $w=\sqrt{U^2+\sin^2 x}$. Multiplying the derivative in $U$ by the positive $(1+U^2)w/U$ gives respectively
$$
 nc-\frac{(n+1)c^2 r}{\sqrt{c^2+w^2(1-r^2)}}-Uw,
$$
$$
 (n+1)r\cos y\frac{1+U^2}{1+U^2r^2}-nc-\frac{2Uw}{1+U^2}.
$$
These expressions follow by differentiating (4) with the original radius determined by $U$. The program checks strict negativity by closed interval subdivision, then evaluates the excess only at the left endpoint. This covers the full range through $0.578$.

For $(13,n,n)$ up to 298 the two forward differences and two backward differences are compared at the enclosed root. For $n\ge300$ the program uses $s=\sin^2(\pi/n)$ from zero through $\sin^2(\pi/300)$, with closed subdivisions. The large-order tangent price is $b-\sqrt{U^2+s}\,L(s)/(1+U^2)$, using $1\le L(s)\le1/\sqrt{1-s}$, including at zero. The other slope is evaluated by the derivative of $Q_{13}$ at 14. The program checks (13), the two angle orderings, the curvature constants used in the boundary cost and the strict slope comparison. Each arithmetic assertion is sufficient without any inference from printed decimal approximations.

