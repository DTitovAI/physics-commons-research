# A lower bound of 19 tangent Michelsons

Denis Titov · PC-91068 · Partial result

**Theorem.** Exact equality in the timing identity of [PC-91068](https://openrsi.foundation/openrsi-physics/commons/p/PC-091068/) requires at least 19 instruments. There is no orbit or distinct-site hypothesis.

Xinglang Zhang and Zhiqing Cui give the reduction to quadratic tests, the rank bound 17 and a 24-instrument construction in [the original note](https://github.com/DelicateNorman/spherical-timing-array/blob/0f3b661fd36cae0b88e3a1648913459449b411e1/proof.pdf). We use their model. The new exclusions exploit the exact loci of the off-diagonal inner products at 17 and 18, with two polynomial certificates on relative orientations. Together with their upper bound this gives $19\le N_{\min}\le24$. No claim of a construction at 19 is made.

## 1. Exact moments and the projection

Write the orientation as $R=(a,b,n)\in SO(3)$, flipping the sign of an arm if necessary. Put
$$
 D=aa^\top-bb^\top,\qquad E=ab^\top+ba^\top=[n]_\times D ,
$$
where $[n]_\times x=n\times x$. Throughout, tensors have the ordinary Euclidean entrywise inner product.

The hypotheses imply that the empirical means of all entries of
$$
 D\otimes D\otimes n^{\otimes k},\qquad 0\le k\le2,                  \tag{1}
$$
are Haar means on $SO(3)$. To see the normalization, averaging $(D:H)^2$ over roll gives $\operatorname{tr}(H^2)-2n^\top H^2 n+(n^\top H n)^2/2$ for trace-free symmetric $H$, by restricting to the tangent plane. The uniform unit vector has even moments of order $2r$ given by the sum of all pairwise Kronecker contractions divided by $(2r+1)!!$ (polarize $\mathbb E(n\cdot v)^{2r}=|v|^{2r}/(2r+1)$). Applying this through order six after multiplying by $(\tau+n\cdot v)^2$ gives exactly
$$
 \frac25\tau^2\operatorname{tr}(H^2)+
 \frac{22|v|^2\operatorname{tr}(H^2)-24|Hv|^2}{105}.
$$
For fixed $\tau,v$ the difference of the two sides restricted to traceless diagonal matrices in any orthonormal basis is a binary quadratic. It vanishes on the three distinct lines where one eigenvalue is zero, by transversality. Therefore it vanishes identically. Varying the basis and polarizing in $H$ and $(\tau,v)$ proves (1). Since $D^2=I-nn^\top$ and $D:D=2$, contractions give the ordinary site moments through degree four.

Form the three unit tensors
$$
 D/\sqrt2,\quad E/\sqrt2,\quad C=\sqrt{3/2}\,\operatorname{Sym}(D\otimes n),
$$
where the symmetrization averages the three positions of $n$. The last tensor is trace-free by $Dn=0$ and $\operatorname{tr}D=0$. Orthogonality of the three placements gives its norm. Their spaces have dimensions $5,5,7$. Under Haar rotations each covariance is the identity divided by its dimension and all cross covariances vanish. Here is a direct justification. A symmetric trace-free tensor of order $l$ represents a homogeneous harmonic polynomial of degree $l$. A rotation-invariant cross kernel of two such spaces restricted to unit vectors is zonal. With one vector fixed the harmonic equation for a zonal function is the Legendre equation of the other degree, so the kernel is a multiple of the corresponding Legendre polynomial. Reversing roles forces zero for different degrees. For equal degrees compare with the identity kernel, which is nonzero, and use polarization. The cross term for $D,E$ has zero trace since $D:E=0$. Unit norms fix the diagonal scalars.

Every covariance just used is covered by (1) because $E,C$ are linear in $n\otimes D$. Stack the rows
$$
 \Phi_i=(\sqrt{5/2}D_i,\sqrt{5/2}E_i,\sqrt7 C_i)
$$
in orthonormal coordinates. Then $\Phi^\top\Phi=N I_{17}$, and $K=\Phi\Phi^\top$ satisfies $K_{ii}=17$ with $K/N$ an orthogonal projection of rank 17. In particular $N\ge17$. At 17 the off-diagonal entries are zero. At 18 the complementary projection has rank one and diagonal $1/18$, so every off-diagonal entry of $K$ has modulus one.

## 2. Two-point coordinates

Take Euler angles $R_i^\top R_j=R_z(\alpha)R_y(\beta)R_z(\gamma)$ with $t=\cos\beta=n_i\cdot n_j$. Use
$$
 X=2(\alpha+\gamma),\quad Y=2(\alpha-\gamma),\quad x=\cos X,\quad y=\cos Y,
 \qquad a_0=(1+t)^2/4,\quad b_0=(1-t)^2/4.
$$
Abbreviate $a_0,b_0$ by $a,b$ below. Put $A=ax,B=by,U=a\sin X,V=b\sin Y$. Direct multiplication gives
$$
 u=D_i:D_j/2=A+B,\quad v=E_i:E_j/2=A-B,\quad
 e=E_i:D_j/2=U+V,\quad w=D_i:E_j/2=-U+V .
$$
Expanding the symmetrization gives
$$
 C_i:C_j=t u+(D_i n_j)\cdot(D_j n_i)=(3t-2)A+(3t+2)B .
$$
For instance the cross term equals $-(1-t^2)(t\cos(2\alpha)\cos(2\gamma)-\sin(2\alpha)\sin(2\gamma))$. Hence
$$
 K_{ij}=(21t-4)a x+(21t+14)b y .                                  \tag{2}
$$
The formulas extend to $t=\pm1$ with the absent angle multiplied by zero. At a given pair we may negate both $x,y$ without changing any certificate below. For off-diagonal tests at the two candidate sizes it suffices to impose $K_{ij}=N-17$.

## 3. Fixed averages

Write brackets for $N^{-2}\sum_{i,j}$ including the diagonal. Put
$$
 z=2abxy,\quad r=a^2(2x^2-1),\quad s=b^2(2y^2-1),\quad L=a^2+b^2+z.
$$
The first thirteen basis functions in order are
$$
 (1,t,t^2,t^3,t^4,z,tL,t^2 L,r,s,tr,ts,t^2(r+s+z)).               \tag{3}
$$
Their bracket vector is
$$
 (1,0,1/3,0,1/5,0,0,22/105,0,0,0,0,0).
$$
To verify this, (1) with $i$ fixed suffices for $t^k u^2$ and $t^k e^2$, $0\le k\le2$. The bracket of $t^kw^2$ equals that of $t^ke^2$ by exchange of the pair. These tests determine the Haar averages of
$$
 u^2+(e^2+w^2)/2=L,\qquad u^2-(e^2+w^2)/2=r+s+z
$$
times $1,t,t^2$. The expression $u v+e w=r-s$ times $1,t$ is also covered since the second instrument contributes one $D_j$ and one $E_j$. For Haar angles, $\alpha,\gamma$ are independent uniform, $t$ uniform on $[-1,1]$, and $r,s,z$ have zero conditional average. In particular $\langle z\rangle=0$ by subtracting the site polynomial $a^2+b^2=(1+6t^2+t^4)/8$ from $L$. Integrating $t^2(a^2+b^2)$ gives $22/105$. This proves the list without requiring site moments of order five or six for the finite array.

## 4. Four nonnegative averages

Define a polynomial and a coefficient by
$$
 J_{d,b}(t)=\sum_{j=0}^d\binom dj\binom{d+b}j
 ((t-1)/2)^j((t+1)/2)^{d-j},\qquad
 d_{lm}(t)=((1+t)/2)^m J_{l-m,2m}(t).
$$
For positive even $m$ let
$$
 W_{lm}^{\pm}=d_{lm}(t)\cos(m(\alpha+\gamma))
 \ \pm (-1)^{l-m}d_{lm}(-t)\cos(m(\alpha-\gamma)).
$$
Append to (3) the four functions
$$
 J_{7,0},\quad W_{9,4}^{+},\quad W_{9,8}^{-},\quad W_{9,8}^{+}.       \tag{4}
$$

Each bracket is nonnegative. To verify the signs, use the unitary action on the symmetric power of degree $2l$ of $\mathbb C^2$. Lift the $z$-rotation to $\operatorname{diag}(e^{-i\alpha/2},e^{i\alpha/2})$ and the $y$-rotation to the real planar rotation by $\beta/2$. These give the usual double cover, as seen by conjugation on the traceless Hermitian matrix with diagonal $(z,-z)$ and upper entry $x-iy$ in spatial coordinates. Opposite lifts act identically in even degree. Let $v_m$ be the normalized symmetric tensor with $l+m$ first and $l-m$ second factors. In the middle rotation its diagonal coefficient is
$$
 \sum_j(-1)^j\binom{l+m}j\binom{l-m}j
 \cos^{2l-2j}(\beta/2)\sin^{2j}(\beta/2)=d_{lm}(t).
$$
A rotation by $\pi$ about $y$ sends $v_m$ to $(-1)^{l-m}v_{-m}$. Therefore the two cross coefficients for $m,-m$ are $(-1)^{l-m}d_{lm}(-t)$, using the complementary angle and the even diagonal formula. Including the $z$ phases now gives the stated $W^\pm$ as diagonal coefficients for $(v_m\pm v_{-m})/\sqrt2$. Use $v_0$ for $J_{7,0}$. The ordered-pair sum is the squared norm of the sum of rotated vectors. The cosine multiples in (4) are $2x^2-1,2y^2-1$ and their double-angle polynomials, as implemented in `basis`.

## 5. Separation

Let $F_N$ be the dot product with (3) followed by (4). Use the integer rows below, also in `check.py`.

    17   144549 -837323 7493 -2283810 100656 0 4328699 0 -293703 2337618 961918 4013776 720740 0 0 0 0
    18   163371 -844152 -1478634 -2408154 -1362703 -1331688 4992656 4994031 -174287 2416606 -1291346 7286514 5478679 -13197 -3426 -24390 -23022

The last four coefficients are nonpositive. Thus $\langle F_N\rangle\le\mu_N$, obtained by using the fixed means in §3 and zeros for the last four entries. At the diagonal use $t=x=y=1$. Direct evaluation gives
$$
 F_{17}(1,1,1)-17\mu_{17}=107929/15,\qquad
 F_{18}(1,1,1)-18\mu_{18}=38258/5 .
$$
The next section proves $F_N>0$ on the entire off-diagonal locus (2) at the corresponding size, including any different instruments with coincident sites. The diagonal alone then implies $\langle F_N\rangle\ge F_N(1,1,1)/N>\mu_N$. This contradiction excludes both sizes.

## 6. Exact sign verification

Run `python3 -I -B check.py` using Python 3.9 or later with assertions enabled. It uses only integer and rational arithmetic. All coefficients, code and outputs accompany the proof.

Let $A_0=(21t-4)a$, $B_0=(21t+14)b$, $k=N-17$. First cover $|A_0|\ge |B_0|$ and substitute $x=(k-B_0 w)/A_0,\ y=w$. The second chart exchanges the roles of the variables and coefficients. The two coefficients have no common zero on $[-1,1]$, so the divisor on the active chart cannot vanish. The entire task on each square $-1\le t,w\le1$ is to prove $P>0$ wherever $G,H\ge0$, with
$$
 P=A_0^4 F_N(t,(k-B_0 w)/A_0,w),\quad
 G=A_0^2-B_0^2,\quad H=A_0^2-(k-B_0 w)^2
$$
in the first chart. The square test may include extra points. The polynomial degrees before substitution are at most 9 in $t$ and at most 4 in total in $x,y$. Clearing four powers of a cubic gives bidegrees bounded by $(21,4)$ including $G,H$.

For each variable of degree bound $m$ use interpolation nodes $(2i-m)/(m+1)$ for $0\le i\le m$. None of the first-coordinate nodes is a pole. Under $u=(1+t)/2$ the univariate Lagrange polynomial for node $j$ is
$$
 \prod_{k\ne j}\frac{(m+1)u-k-1/2}{j-k}.
$$
The routine `transform` multiplies linear factors in the basis $u^i(1-u)^{d-i}$ and divides by $\binom mi$ upon completion. Tensor interpolation in `coeff` thus returns exact Bernstein arrays up to a positive common multiplier for each polynomial. Values at inactive poles need never be computed.

On a rectangle the polynomial lies between the extreme Bernstein coefficients. Accept the rectangle if the minimum coefficient of $P$ is positive or if all coefficients of $G$ or all of $H$ are strictly negative. Otherwise split alternately in the two coordinates at the midpoint, using de Casteljau subdivision. The factors of two in `bisect` clear a positive common denominator. Both closed children must pass. Reaching the depth guard without a certificate is an error.

The resulting (leaf count, maximum depth) pairs for elimination of $x$ then $y$ are $(38,7),(636,25)$ at 17, and $(41,9),(43,9)$ at 18. No tolerance or sampling assumption enters the inequality. The accompanying `crosscheck.py` additionally tests tensor contractions on rational rotations and verifies the interpolation on a second grid of full size. It repeats the subdivision using explicit binomial sums with the other coordinate first.

At size 19 the complementary projection has rank two. Its off-diagonal entries need not have a single magnitude. A proof about the larger sizes would require further constraints or a construction. The certificates above make no assertion there.

