# Invisible hull changes in any nine longitudinal modes and an obstruction at rank four

Denis Titov · PC-91425 · partial result for review

## 1. What is established

Use [PC-91425](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91425) and the [proposal #14106](https://github.com/OpenRSI-Foundation/physics-commons/issues/14106). X. Zhang and Z. Cui's [research note](https://github.com/DelicateNorman/wigley-wave-twins/blob/31bc86e72b9dac8131354ee0677c97ce49fde086/proof.md), abbreviated ZC, gives the degree-free lower bound four, an explicit rank-nine example, and uniqueness up to scale within degrees $(20,79)$. I use their endpoint tests in the second part. The first part gives a different, sufficient construction by a dimension argument.

Let $U_d$ consist of real even polynomials of degree at most $2d$ vanishing at $x=1$ with zero integral on $[-1,1]$. Let $V_e$ consist of real polynomials of degree at most $e$ with
$b(0)=b'(0)=b(1)=\int_0^1 b=0$. For $e\ge3$ its dimension is $e-3$, by taking out $y^2(1-y)$ and using one integral condition. In the question the change $h$ belongs to $U_d\otimes V_e$ for some $d,e$. Write $f_0=(1-x^2)(1-y^2)$ and $f_\pm=f_0\pm\epsilon h$. Call $h$ invisible if the two resistance curves agree at every positive Kelvin number. Include zero when counting dimensions.

**Theorem 1 (prescribed modes).** For every $r$-dimensional subspace $U\subset U_d$, the dimension of the invisible space in $U\otimes V_e$ is at least
$$
 (r-8)(e+1)-4r-30d-15. \tag{1}
$$
In particular **any nine independent admissible longitudinal profiles** admit a nonzero invisible change in their span, with $e\le30d+51$. Its separation rank is at most nine. The invisible space for the same nine profiles without a depth degree cutoff is infinite-dimensional. Any finite collection of additional homogeneous linear conditions still permits nonzero changes by increasing $e$. No claim is made that all nine coefficients must be used.

**Theorem 2 (restricted rank four).** Take the actual longitudinal space of $h$, the span of its coefficients as a polynomial in $y$. Its pivot orders are the distinct possible orders of vanishing at $x=1$ of its nonzero elements. If $h$ is invisible of rank four and both parities occur in those orders, they must be
$$
 \{2u,2u+1,2v,2v+1\},\qquad 1\le u<v.
$$
There is also an exact matching condition on the two leading depth jets in §4. Thus any four-dimensional longitudinal space with pivots $1,2,3,4$ admits no nonzero invisible change of any depth degree. This includes the full space $U_5$ (degree at most ten). Indeed the only possible multiple of $(1-x^2)^5$ in that space is zero by integration. Its dimension is four and all four pivots are at most four.

These results neither improve the known numerical interval $4\le r_{\min}\le9$ nor decide whether the exceptional patterns occur. The universal quantifier on the chosen profiles and the depth-independent pivot restriction are the additions. The signed example for a single speed in [Dambrine, Pierre and Rousseaux](https://arxiv.org/abs/1410.2800), after Proposition 3.12, addresses a different kernel.

## 2. A sufficient primitive

The transforms $F_f(k,t)$ in the question are real for real arguments by evenness. Subtracting the two squares leaves $4\epsilon F_{f_0} F_h$. This gives a linear test on $h$. Every change constructed here also preserves taper for small fixed $\epsilon$. In fact $h$ is divisible by $(1-x^2)y^2(1-y)$, its $x$ derivative by $x(1-y)$ and its $y$ derivative by $y(1-x^2)$. Divide the baseline and corresponding derivatives by the same factors as the perturbations (use $(1-x^2)(1-y)$ for the values). The baseline magnitudes after division are bounded below on the rectangle and the perturbation quotients are bounded. The choice is independent of speed.

Fix a basis $a_i$ of $U$, write $h=\sum_i a_i b_i$, and let $X_i(k)=\int_{-1}^1 a_i(x)e^{ikx}\,dx$, $Z_i(t)=\int_0^1 b_i(y)e^{-ty}\,dy$. Subscript zero denotes the factors of $f_0$. Set
$$
 s=\nu/4,\qquad t=s\lambda^2,\qquad k=4\sqrt{st},\qquad D=d+2.
$$
The angular measure becomes $t^{3/2}\,dt/(2s^2\sqrt{t-s})$. Write $C=\cos(2k)$, $S=k\sin(2k)$. Then
$$
 X_0=4(\sin k-k\cos k)/k^3,\quad
 t^3 Z_0=B(t)=t^2-2+2(t+1)e^{-t},
$$
$$
 (st)^D X_0 X_i=H_{i,0}(st)+C H_{i,1}(st)+S H_{i,2}(st).
$$
Each $H$ is a real polynomial of degree at most $d$. Indeed endpoint integration by parts gives cosines divided by even powers from 2 through $2d$ and sines divided by odd powers from 3 through $2d+1$ for $X_i$. Products with $X_0$ have even denominators from 4 through $2d+4$ or odd denominators from 5 through $2d+3$. For the latter, passing to $S$ adds one denominator power. Now $k^2=16st$ proves the assertion.

Let $\gamma=-D-3/2$ and set $H_i=(H_{i,0},H_{i,1},H_{i,2})$. Up to a nonzero factor depending only on $s$, the target integrand is
$$
 \frac{t^\gamma}{\sqrt{t-s}} (1,C,S)\cdot\sum_i H_i(st) B(t)Z_i(t).
$$
Seek a primitive $t^{\gamma+1}\sqrt{t-s}(P+CQ+SR)$, where $P,Q,R$ have degrees at most $d-1,d-1,d-2$ in $s$ and coefficient functions of $t$ specified below. With $\mathcal D=t\partial_t+\gamma+1$, impose
$$
 (t-s)\left(\mathcal DP,\ \mathcal DQ+16stR,\ (\mathcal D+1/2)R-Q\right)
       +\tfrac12 t(P,Q,R)
       =\sum_i H_i(st) B(t)Z_i(t). \tag{2}
$$
This suffices by $tC_t=-S$ and $tS_t=S/2+16stC$. The left side has degree at most $d$ in $s$ in all three components.

## 3. Counting constraints without spurious solutions

For $k\ge-1$ let $L_k$ be the real space of Laplace transforms of two unrelated polynomial densities of degrees at most $e$ on $[0,1]$ and $[1,2]$, plus point distributions at $0,1,2$ of derivative orders zero through $k$ (none for $k=-1$). These coordinates are independent. Indeed the transform is entire, its restriction to the imaginary axis determines a compactly supported distribution by Fourier inversion, and on each open interval the density is determined first. Thus
$$
 N_k=\dim L_k=2(e+1)+3(k+1).
$$
Both $t$ and $t\partial_t$ take $L_k$ into $L_{k+1}$. On distributions in depth $\xi$ these act by differentiation and by $-(\xi\,\cdot\,)'$, respectively. The polynomial degrees in the interiors do not increase. Since $Z_i$ and $e^{-t}Z_i$ come from the two intervals, the coefficient of $s^j$ on the right of (2) belongs to $L_{j+1}$.

Choose the coefficient of $s^j$ in each of $P,Q,R$ from $L_{j-1}$. On the left, even the operations $t\mathcal D$ on index $j$, $t^2$ on index $j-1$, and $t$ on index $j-2$ fit in $L_{j+1}$. Thus (2) imposes at most $3\sum_{j=0}^d N_{j+1}$ scalar linear constraints. The primitive vanishes at $t=s>0$ by analyticity of the coefficients. At infinity for fixed $s>0$, $P,Q$ grow at most as $t^{d-2}$ and $R$ at most as $t^{d-3}$ for $d\ge3$, since the density contributions are $O(1/t)$. The prefactor is $O(t^{-D})$ and $S=O(\sqrt t)$, so this endpoint also vanishes. Only $r\ge9$ requires proof since (1) is otherwise negative, and here $d\ge10$.

There are no solutions of (2) supported solely on auxiliary variables. For fixed $s>0$ take a first nonvanishing Taylor coefficient of the vector $(P,Q,R)$ at $t=s$, of order $j$. When all $b_i=0$, (2) would give this vector coefficient times $s(j+1/2)$ equal to zero. Therefore for each fixed $s$ all three functions vanish identically. Vary $s$ to recover their individual coefficients. Projection onto the $b_i$ is consequently injective on the solution space, and independence of the $a_i$ gives the same for projection onto $h$.

Subtracting the number of equations from the number of unknowns gives
$$
 r(e-3)+2\sum_{j=0}^{d-1}N_{j-1}
 +\sum_{j=0}^{d-2}N_{j-1}-3\sum_{j=0}^d N_{j+1},
$$
which is (1). For rational profiles one may form this system by differentiating densities with their endpoint jumps and solve over the rationals. This is an existence and dimension bound. ZC's low-degree example is much more economical for its particular space.
## 4. A necessary matching of corner jets

Use the notation and endpoint separation lemma of ZC §§3–4, equations (5)–(9). Here are the precise parts needed. Let $n_a$ be the least total order of a nonzero derivative at $(1,a)$ for $a=0,1$ (waterline and keel), and set
$$
 P_a(X)=\sum_{j+b=n_a}(-1)^{a+b}4^{b+1}
 \partial_x^j\partial_y^b h(1,a) X^j,\qquad X=\lambda/i .
$$
Each exponent occurring in either polynomial is a pivot order. Indeed the corresponding polynomial $\partial_y^b h(x,a)$ has vanishing order exactly $j$ at $1$. The dimension of the longitudinal space equals the number of pivot orders by elimination in powers of $x-1$.

For clarity, endpoint expansion of a transform gives a summand for end $\sigma=\pm1$ and depth $a$, with phase $\exp(i\nu\lambda\sigma-\nu\lambda^2 a/4)$ and coefficient
$$
 \frac{\sigma^{j+1}(-1)^{a+b}4^{b+1}\partial_x^j\partial_y^b f(1,a)}
 {\nu^{j+b+2} X^{j+2b+3}}.
$$
In the product, incorporate $X^4$ from the weight and group by the sums $l$ of end signs and $q$ of depths. For $l=2$ the phase exponent is $-\nu\phi$, $\phi=q\lambda^2/4-2i\lambda$. Denote by $A,A_+$ the first possible coefficient and its successor in inverse powers of $\nu$. The necessary endpoint conditions are
$$
 A(1)=0,\qquad A_+(1)=-A'(1)/(2z_q),\qquad z_q=q/2-2i. \tag{3}
$$
For $q>0$ also $A(4i/q)=0$. These statements allow zero coefficients at the first possible order. They follow from ZC (7). The first two are the first endpoint terms with the square-root weight, and a nonvanishing leading coefficient at the simple zero of $\phi'$ would give an uncancellable highest pole in that rational identity. ZC proves necessity by separating the three exponential decay rates and then the different oscillatory frequencies. Thus these are conditions on a continuum of speeds.

For $q=2$, $A$ is a nonzero monomial times $P_1(X)$. In particular $P_1(-i)=P_1(2)=0$. ZC §4 proves that $P_1$ has at least four terms, using also $l=0$. Recall one further consequence of that argument:
$$
 \Re[(1/z_2-1)A'(1)]=0 . \tag{4}
$$
Indeed for $l=0,q=2$ the leading coefficient and the next endpoint value are twice the real parts of the respective $l=2$ data. The leading baseline derivative is the same at the two ends. Terms involving the next baseline derivative multiply $P_1(-i)$ or its conjugate at the endpoint and drop out. Applying (3) with phase derivative $1$ to that frequency gives (4), regardless of the number of terms. Similarly the pure waterline group $l=2,q=0$ gives $P_0(-i)=0$.

For rank four with mixed pivot parity, $P_1$ therefore uses all four pivots, two even and two odd since each parity must cancel separately at $-i$. Write $P_1=E+O$ with the indicated even and odd parts. Each nonzero part of either $P_a$ is a binomial proportional to
$$
 X^j(X^{2m}-(-1)^m),\qquad m\ge1. \tag{5}
$$
In particular its value at 2 is nonzero and its root at $-i$ is simple.

Consider the mixed phase $l=2,q=1$. The first contributions from each endpoint of $h$ have the following coefficients and inverse powers:
$$
 \begin{array}{c|c|c}
 &\text{coefficient}&\text{index}\\ \hline
 y=0 & W=64 X^{-2n_0-5}P_0(X)&n_0+6\\
 y=1 & K=-8 X^{-2n_1-3}P_1(X)&n_1+5 .
 \end{array} \tag{6}
$$
Here $W,K$ are viewed as functions of $\lambda$. Factors $64,-8$ are from the first baseline derivatives at keel and waterline. Write $a=W'(1), b=K'(1)$. In the pure groups the leading coefficients are $-X^2 W/8$ and $-8X^{-2} K$, respectively. Hence by (3) the next coefficients of the two parts in (6), evaluated at $\lambda=1$, are $-a/(2z_0)$ and $-b/(2z_2)$. In detail, replacing one leading baseline by the other multiplies both the derivative of the first coefficient and the value of the next by the same factor at $1$, since all terms containing the leading jet of $h$ vanish there. The keel multiplier at $1$ is real, so (4) says $b/z_2$ is real: for $b=z_2 t$ it reads $\Re(2it)=0$.

There are three alternatives.

* If $n_1<n_0+1$, the critical point for the mixed phase forces $P_1(4)=0$ in addition to $P_1(2)=0$. This is impossible. Indeed the ratio of the values at 4 and 2 of (5) is
$$
 2^j g(m),\qquad g(m)=\frac{16^m-(-1)^m}{4^m-(-1)^m}.
$$
Since $g(m)$ is a quotient of odd integers, equality of the two ratios would require the smallest even and odd exponents to coincide. This compares rational ratios only, with no arithmetic restriction on the actual coefficients.
* If $n_1>n_0+1$, (3) for the mixed phase gives $a/z_0=a/z_1$, as the other leading jet has zero value at $1$ even if it occurs at the next index. Thus $a=0$, impossible because each nonzero parity part has a simple root and their derivatives have perpendicular complex phases.
* At $n_1=n_0+1$ the relation is
$$
 a/z_0+b/z_2=(a+b)/z_1,\qquad\text{hence}\quad a/z_0=b/z_2 .
$$
Thus $a$ is purely imaginary and equals the imaginary component of $b$ (as a vector on the imaginary axis). The common Laurent power in (6) is odd. The even exponents yield the imaginary part along real $\lambda$, the odd exponents the real part. By simplicity and proportionality in (5) this gives **$64P_0=-8E$**. The critical point for the mixed phase now implies $O(4)=-2E(4)$, whereas $O(2)=-E(2)$. The rational ratios above show that the smallest odd exponent exceeds the smallest even one by exactly one. Then the two gaps $2m$ agree, since $g(m)$ increases strictly: it lies between $4^m-1$ and $4^m+1$, inclusive. Evaluation at 2 gives **$O(X)=-XE(X)/2$**.

This proves the pivot assertion and the additional jet relations, including the tie $n_1=n_0+1$. Any lower rank is already excluded by ZC. No global construction is implied by these necessary leading conditions. The paired and single-parity cases, higher orders at the corners and intermediate ranks remain to be resolved.

## 5. Reproduction

The [local checks](check.py) test the dimension count, transform degree bounds, pivot sets and the surviving leading-order relations using exact integer and rational arithmetic. See [output](check.txt). They are consistency checks. The universal claims follow from the arguments above, including the cited ZC endpoint lemma in §4.
