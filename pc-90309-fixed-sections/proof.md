# A cubic and a quartic for the reversal-fixed 31-image locus

Denis Titov · Independent researcher · PC-90309 · Partial result

## 1. Statement and scope

Use the notation of [PC-90309](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90309). Restrict to
$$
 a>1,\quad e>a,\quad b=ae,\quad d=a^2,\quad m=p>0,\quad n=q>0 .
$$
These are exactly the fixed parameters of the reversal in [Zhang and Cui, issue 2813](https://github.com/OpenRSI-Foundation/physics-commons/issues/2813). They already join the two examples of [Jung](https://doi.org/10.5281/zenodo.25340120) to a symmetric point $H$. They also give a general length-twelve trace test and derive a cubic for the three fixed off-axis conjugate pairs. See their [fixed-locus analysis](https://github.com/DelicateNorman/collinear-lens-path/tree/0005cad68b53dc98c9290078c060a5491476da43/mirror). We use their symmetry and recover their cubic in different coordinates.

**Theorem.** On the full fixed locus a second polynomial of degree at most four, together with the cubic and explicit strict signs, resolves membership in the 31-image region. For fixed $a,e,m$ the allowable set of $n>0$ has at most **four** connected components. At
$$
 a=59/25,\qquad e=205/59,\qquad b=41/5,\qquad m=33
$$
the set is exactly **one open interval** $(\lambda_-,\lambda_+)$ with
$$
 4.03777<\lambda_-<4.03778,\qquad 4.58088<\lambda_+<4.58089 .
$$
Section 5 defines the endpoints algebraically. Section 6 exhibits a second section with exactly **three** intervals at $a=5/2$, $e=5$, $m=431/5$. All three join one another by changing the two masses, and connect to $H$ by a further explicit path. It follows that this entire interval lies in the component containing both examples, using the previously established paths through $H$ at $n=21/5$.

The theorem does not bound the number of components in the unrestricted chamber, prove that every component meets the fixed locus or assert that distinct intervals belong to distinct global components.

## 2. Coordinates from the two imaginary parts

Write $c=1/a,\ B=e,\ M=m/a^2,\ N=n/a^2,\ Z=z/a,\ W=y$. Thus $0<c<1$ and $Bc>1$. In these variables the image equations read
$$
 Z-cW=P(\bar Z),\qquad W-cZ=P(\bar W),\qquad
 P(x)=\frac M{x-1}+\frac N{x-B}.
$$
There are nine distinct axial solutions by Jung, Proposition 4. Equivalently on each primary interval the first equation gives an increasing real $W$ ranging from $-\infty$ to $\infty$ with derivative greater than $1/c$. The second residual strictly increases from negative to positive infinity on each of the three subintervals separated by $W=1,B$. Regularity in two real dimensions is addressed below.

Choose $\Im Z>0$ for a nonreal conjugate pair. Then $\Im W\ne0$ by the second equation. For $v=\Im W/\Im Z$ the imaginary and real parts of the first give
$$
 \frac M{|Z-1|^2}+\frac N{|Z-B|^2}=1-cv,\qquad
 \frac M{|Z-1|^2}+\frac {BN}{|Z-B|^2}=c(\Re W-v\Re Z).
$$
The second left side is positive. After exchanging $Z,W$ its value is multiplied by $-1/v$, so $v<0$.

Write $W=h-tZ$ with $t=-v>0$ and $h$ real. Set
$$
 r=\frac{ch}{1+t},\qquad u=\frac{1-t}{1+t},\qquad
 i=\frac{1+u}2,\quad j=\frac{1-u}2,\quad
 l=\frac{1+c}2,\quad k=\frac{1-c}2,\quad L=Bl-r,\quad R=r-l .
$$
Here $i,j$ are positive real weights, $iW+jZ=r/c$, and exchange followed by conjugation sends $u$ to $-u$. Solving the preceding two equations gives
$$
 |Z-1|^2=\frac{iM(B-1)}{L+Bk u},\qquad
 |Z-B|^2=\frac{iN(B-1)}{R-k u}.                                      \tag{1}
$$
For $W$ replace $u$ by $-u$ throughout, including in $i$. All four denominators must be positive. Subtracting the squared distances gives
$$
 x=\Re Z=\frac{1+B+i[M/(L+Bku)-N/(R-ku)]}{2},\qquad
 H_Z=|Z|^2=B+i[BM/(L+Bku)-N/(R-ku)] .
$$
Use $x',H_W$ for the expressions at $-u$. Compatibility is
$$
 ix'+jx=r/c,\qquad i^2 H_W-j^2 H_Z=(r/c)(ix'-jx).                    \tag{2}
$$
These identities make $i^2(H_W-x'^2)=j^2(H_Z-x^2)$. If $H_Z-x^2>0$, take $Z$ with real part $x$ and that squared height, then $W=(r/c-jZ)/i$. This recovers all four distances and hence both complex equations by their real and imaginary parts.

## 3. The two root tests

For $u=0$, equation (2) gives $x=r/c$, and $W=\bar Z$. There is one conjugate pair per distinct real root of
$$
 C=2(2r/c-1-B)LR-MR+NL=0,\quad l<r<Bl,\quad
 J=M(B-1)-2L(r/c-1)^2>0 .                                          \tag{3}
$$
Indeed $J/(2L)$ is precisely the squared height.

For $u\ne0$ put $s=u^2$ and
$$
 X=\frac{(1-s)M}{L^2-B^2k^2s},\qquad
 Y=\frac{(1-s)N}{R^2-k^2s}.
$$
Expanding (2) and dividing the second residual by $u$ gives
$$
 LX-RY=4r/c-2(1+B),\quad
 B(B-lr/c)X+(1-lr/c)Y=2r(1+B)/c-4B .
$$
Define
$$
 \begin{aligned}
 D&=2c(B+1)r-(1+c)(Bc+r^2), &
 \gamma&=c(B-c)(Bc-1),\\
 \alpha&=\frac{4(Bc-1)}{c(B-1)}, &
 \beta&=\frac{4(B-c)}{c(B-1)},\\
 A&=\alpha(r-c)^2, & T&=\beta(Bc-r)^2.
 \end{aligned}
$$
The determinant is $(B-1)D/(2c)$ and the two Cramer identities are $DX=A,\ DY=T$. For a physical root $R>0$, hence $r>l>c$. Since $X,Y>0$, we have $D>0$ and $r\ne Bc$. The interval $I=\{D>0\}=(r_-,r_+)$ has
$$
 c<r_-<1<Bc<r_+<B
$$
by direct evaluation at those four arguments. Further set
$$
 E=MD-B^2k^2 A,\qquad U=E-A(B-r)(Bc-r),\qquad V=(1+c)DE-\gamma U .
$$
The equations for the two masses become
$$
 E(1-s)=A(B-r)(Bc-r),\qquad
 (ND-k^2 T)(1-s)=T(r-1)(r-c).
$$
In particular $E\ne0$, $s=U/E$. Eliminating $s$ and cancelling $\alpha\beta(r-c)(Bc-r)$ gives
$$
 \begin{aligned}
 Q={}&D\left[\frac{M}{\alpha}(r-1)(Bc-r)
                  -\frac{N}{\beta}(B-r)(r-c)\right]\\
     &+k^2(B-1)r[B(1+c)-(B+1)r]\,(r-c)(Bc-r).
 \end{aligned}                                                       \tag{4}
$$
This is nonzero since $Q(Bc)<0$. The remaining signs have a short polynomial form. Substituting $X=A/D,\ Y=T/D$ in the expression for height gives
$$
 H_Z-x^2=
 \frac{(r-c)^2(Bc-r)^2}{c^2(1-u)^2D^2}
      [(1+c)D-\gamma u^2],\qquad
 (1+c)D=\gamma-[(1+c)r-c(1+B)]^2 .                                  \tag{5}
$$
For example use $M/(L+Bku)=(L-Bku)X/(1-u^2)$ before expanding. The symbolic checks in [check.py](check.py) include (2)–(5).

It follows that the second test is exactly
$$
                   Q=0,\qquad D>0,\qquad UV>0.                      \tag{6}
$$
In detail, $UV>0$ precludes $E=0$ and is equivalent for $D>0$ to $0<s<(1+c)D/\gamma\le1$. At a root of (6), $r\ne Bc$ and the first mass equation therefore recovers the second by (4), including when $r=1$. Both denominator products in $X,Y$ are positive since $M,N,A,T,D,1-s$ are positive. All expressions for $x,H_Z,x',H_W$ are defined. For either sign $u=\pm\sqrt{s}$, (2) and (5) reconstruct genuine nonreal points. In particular the squared distances in (1) and their partners are then positive, so every individual denominator has the required sign. The two choices of $u$ give distinct conjugate pairs since $u$ is an invariant of a pair.

Consequently the number of distinct physical images before imposing regularity is $9+2n_C+4n_Q$ where $n_C,n_Q$ count admissible distinct real roots in (3),(6). The value 31 requires and is obtained by $n_C=3,\ n_Q=4$. All four original poles are mutually distinct. The [length lemma](length.md) then forces every one of these 31 intersections to be simple, including the axial ones. This establishes the equivalence for the stated regular image count.

## 4. A uniform bound for sections parallel to the outer mass

Fix $c,B,M$ and vary $N>0$. On the specified open intervals the equations are graphs over $r$. For the cubic,
$$
 N_C(r)=\frac{M(r-l)}{Bl-r}-2(2r/c-1-B)(r-l).
$$
Its derivative is the sum of $Ml(B-1)/(Bl-r)^2$ and an affine function, hence strictly convex. There are at most two critical points. For the quartic solve (4) for $N=N_Q(r)$ on $I$. Its denominator is proportional to $D(B-r)(r-c)$ and numerator has degree at most four. All four poles of this representation are distinct and outside the open interval $I$. Partial fractions make the derivative a linear combination of four functions $(r-h_j)^{-2}$. If it vanishes identically then $N_Q$ is constant, zero by evaluation at $Bc$, so the target is impossible.

Otherwise the derivative has at most three distinct zeros. To see this, the Wronskian of every initial segment is nonzero. Factor $(r-h_j)^{-2}$ from each column and $(-1)^t(t+1)!$ from derivative row $t$ starting at zero, leaving a Vandermonde in the distinct $(r-h_j)^{-1}$. For completeness divide the linear combination by the first function and differentiate. The shortened family of differentiated quotients retains nonzero initial Wronskians by the product rule, since the Wronskian of $1$ and the quotients equals the original one divided by the corresponding power of the first function. Rolle's theorem and induction give the zero bound, with constant multiples of the first function immediate.

Three and four distinct roots require exactly two and three critical points, respectively, by Rolle. No admissible maximal fiber can include a critical point, since this would give a repeated root and exceed the degree when all distinct roots were counted. Thus each of the three and four open monotone branches must contribute one root.

The sign set $J>0$ on $(l,Bl)$ has at most two intervals by the cubic degree. The sign set $UV>0$ in $I$ has at most four intervals. Indeed its degree is at most eight, and at each endpoint of $I$ the value is $-\gamma U^2\le0$. Every positive interval therefore costs two zeros counting multiplicity, including any zeros at the endpoints and a double charge at a shared internal zero. An identically zero polynomial would give no interval. Cutting at the critical points gives at most $2+2=4$ pieces for the cubic and $4+3=7$ for the quartic.

At most six of the seven possible quartic pieces can actually meet $N>0$. Otherwise all three critical points would have to split open positive-sign intervals, since each cut can increase the number of pieces by at most one. At $r=Bc$ we have $U=E$ and
$$
 UV=-[(1+c)r-c(1+B)]^2E^2\le0 .
$$
This point lies in $I$, so under that hypothesis it cannot be a critical point. It lies inside an open monotone branch where $N_Q(Bc)=0$. Since the positive-sign intervals number four and none can pass through $Bc$, we must also check that pieces occur on both sides within this branch. If it is an interior branch, its two ends are critical points with positive sign, so they do. If it is an exterior branch, one end is critical with positive sign. At the other end, $N_Q$ tends to positive infinity. Indeed the last term of (4) is strictly positive at both endpoints of $I$, since $1<B(1+c)/(B+1)<Bc$ and $r_-<1<Bc<r_+$. The coefficient of $N$ tends to zero from below. Thus the critical end of this exterior branch is on the side with negative $N_Q$. In either case at least one split piece cannot meet $N>0$, because strict monotonicity makes $N_Q$ negative throughout one side of the branch. This proves the six-piece assertion.

Take each piece's image in the $N$ axis and intersect with $N>0$. For membership one must intersect the seven branch ranges, each a union of open intervals. If any is empty we are done. The intersection of unions with $k_i$ components has at most $1+\sum_i(k_i-1)$ components, by intersecting their convex hulls and deleting the internal gaps, possibly singleton gaps. Here this gives at most $1+(4-3)+(6-4)=4$. Scaling to $n$ preserves the bound.

## 5. Complete section through the symmetric example

Substitute $c=25/59,\ B=205/59,\ M=33c^2,\ N=\lambda c^2$. The lower endpoint is the unique zero of $\operatorname{disc}_r Q$ in $(4.03777,4.03778)$. The upper endpoint is the unique zero of $\operatorname{Res}_r(Q,U)$ in $(4.58088,4.58089)$. All terminating decimals in these brackets are rational numbers.

It suffices to cut the positive axis by the two discriminants, the leading coefficient of $Q$ in $r$ and the three resultants of $(C,J),(Q,U),(Q,V)$. The cubic leading coefficient is constant. At $l,Bl$ it is $C$ itself that cannot vanish, by positivity of the masses. At $D=0$ the sign $UV>0$ is impossible, so a change in admissibility there must already pass through a zero of $UV$. Away from cuts the roots move continuously without collisions or escape, and the universal root tests are constant. No cut can itself be admissible. In particular a vanishing resultant at a putatively admissible value would give a common root, necessarily real since all roots of the respective cubic or quartic would then be real, contrary to the strict test.

For each sample the exact test for all roots of $p$ distinct, real and satisfying $h>0$ is positive definiteness of the matrix with entries $\operatorname{Tr}(h(T)T^{i+j})$ for $0\le i,j<\deg p$, where $T$ is multiplication by $r$ modulo $p$. Repeated roots make the form singular since the trace kills nilpotents. For simple roots evaluation diagonalizes the real-root contributions with weights $h$ and gives a two-dimensional indefinite or zero block for each nonreal pair. This proves the criterion. Check leading principal minors exactly.

The [code](check.py) isolates each cut separately, checks counts by exact root counting, orders the disjoint rational intervals and tests one rational point per chamber. It checks the matrix answers also by univariate root isolation, refining to sign-constant neighborhoods for each test. The [transcript](checks.txt) lists the ten cuts with rational enclosures. In order of increasing $\lambda$ the four bits for $(C,LR),(C,J),(Q,D),(Q,UV)$ are

~~~
0000 0000 1100 1100 1111 1110 1100 0000 0000 0000 0000
~~~

Only the fifth chamber survives, bounded by the stated discriminant and resultant. The same test succeeds directly at $21/5$. This is a determination of the full positive section, without extrapolating beyond that family.

## 6. Three intervals in a single section and two bypasses

Now take $c=2/5$, $B=5$, $m=431/5$ and again $N=\lambda c^2$. Thus $a=5/2$, $b=25/2$, $e=5$, $d=25/4$. Apply the same six tests as in §5 to the whole positive axis. With the same convention on bits the successive chamber results are

~~~
0000 0000 0010 1110 1111 1110 1111 1011 1111 1110 0010 0000 0000 0000 0000
~~~

They give **three open intervals**. Every entry in the table denotes the unique zero of the named resultant in the adjoining rational bracket. For example $QU$ denotes $\operatorname{Res}_r(Q,U)$.

| Interval | Left endpoint | Right endpoint |
|---|---|---|
| 1 | $QU$ in $(5.83864,5.83865)$ | $QV$ in $(5.84185,5.84186)$ |
| 2 | $QV$ in $(6.54027,6.54028)$ | $CJ$ in $(7.38172,7.38173)$ |
| 3 | $CJ$ in $(7.64846,7.64847)$ | $QU$ in $(7.81856,7.81857)$ |

The two internal gaps have different origins. In the first, the quartic fails the height test, while in the second the cubic fails it. All three intervals communicate in the two-mass plane with these fixed positions. In the original masses $m,n$ follow the polygonal path through these vertices in order:
$$
 \begin{aligned}
 &(86.2,5.84),\ (86.16,5.84),\ (86.16,6.55),\ (86.2,6.55),\\
 &(86.2,7),\ (86.205,7),\ (86.205,7.7),\ (86.2,7.7).
 \end{aligned}
$$
All decimal coordinates here are exact. Hence the first gap is traversed at a smaller inner mass and the second at a larger one. In particular no monotone change of $n$ at that fixed $m$ can suffice between these intervals. Even allowing backtracking in $n$ alone would not help.

For a path from $(86.2,7)$ to $H$ work in the four coordinates $(c,B,M,N)$. Denote the starting quadruple by $P_0=(2/5,5,86.2(2/5)^2,7(2/5)^2)$ and the quadruple of §5 at $\lambda=21/5$ by $P_1$. Use
$$
                 (1-t)P_0+tP_1+t(1-t)(0,0,-2,1/10),\quad 0\le t\le1 .
$$
Indeed $0<c<1$, $Bc\ge (2/5)(205/59)>1$, both masses stay positive (the subtraction is at most $1/2$), and all original parameters are recovered continuously by the inverse substitutions in §§1–2.

**Certification of the paths.** In the function named routes in [check.py](check.py) substitute each segment or the quadratic path into $C,J,Q,U,V$. The rational denominators divide products of nonzero constants and powers of $c,B-1,Bc-1,B-c$, so they can be cleared everywhere along the path. Specialization preserves the cubic leading term, and the quartic leading term is tested. For each piece the same six cut polynomials as in §5 have no zeros on $[0,1]$. In detail, for a polynomial $\sum a_i t^i$ of degree $d$ the coefficients in the Bernstein basis on that interval are $b_j=\sum_{i\le j}\binom ji a_i/\binom di$. Strict agreement of all signs excludes zero by nonnegativity and the partition of unity. When needed, successive adjacent averages give the two half-interval coefficient lists by de Casteljau subdivision. The [output](checks.txt) reports the degree and maximum subdivision depth for each test. Only one bisection is required, in the sixth test on the second segment. Since $(86.2,5.84)$ and $(86.2,7)$ are certified inside, all these paths preserve 31 regular images. This joins the entire three-interval section to the previously identified component.

Combining §§4 and 6, the maximum number of intervals in a fixed-position section of this kind, varying the common outer mass only, is either **three or four**. The example prevents an argument for global connectivity based on interval fibers in that coordinate.
