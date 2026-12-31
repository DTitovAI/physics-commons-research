# A corrected lower bound of 18 tangent Michelsons

Denis Titov · PC-91068 · Partial result

**Theorem.** Exact equality in the timing identity of [PC-91068](https://openrsi.foundation/openrsi-physics/commons/p/PC-091068/) requires at least 18 instruments. There is no orbit or distinct-site hypothesis.

Xinglang Zhang and Zhiqing Cui give the reduction to quadratic tests, the rank bound 17 and a 24-instrument construction in [the original note](https://github.com/DelicateNorman/spherical-timing-array/blob/0f3b661fd36cae0b88e3a1648913459449b411e1/proof.pdf). We use their model. The corrected bound is $18\le N_{\min}\le24$ without an orbit or distinct-site assumption. The rank-17 projection forces zero off-diagonal kernel at 17. I use [Schuture’s correction and replacement certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/11012#issuecomment-8213203681) to rule out 17 by exact rational Bernstein subdivision. My earlier exclusion of 18 relied on an unjustified fifth moment and is withdrawn. The upper bound is due to Zhang and Cui.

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
The formulas extend to $t=\pm1$ with the absent angle multiplied by zero. At a given pair we may negate both $x,y$ without changing the even kernels below. For off-diagonal tests at the two candidate sizes it suffices to impose $K_{ij}=N-17$.

## 3. Fixed averages

Write brackets for $N^{-2}\sum_{i,j}$ including the diagonal. Put
$$
 z=2abxy,\quad r=a^2(2x^2-1),\quad s=b^2(2y^2-1),\quad L=a^2+b^2+z.
$$
The first thirteen basis functions in order are
$$
 (1,t,t^2,t^3,t^4,z,tL,t^2 L,r,s,tr-t^5/16,ts-t^5/16,t^2(r+s+z)).               \tag{3}
$$
Their bracket vector is
$$
 (1,0,1/3,0,1/5,0,0,22/105,0,0,0,0,0).
$$
To verify this, (1) with $i$ fixed suffices for $t^k u^2$ and $t^k e^2$, $0\le k\le2$. The bracket of $t^kw^2$ equals that of $t^ke^2$ by exchange of the pair. These tests determine the Haar averages of
$$
 u^2+(e^2+w^2)/2=L,\qquad u^2-(e^2+w^2)/2=r+s+z
$$
times $1,t,t^2$. The expression $u v+e w=r-s$ times $1,t$ is also covered since the second instrument contributes one $D_j$ and one $E_j$. For Haar angles, $\alpha,\gamma$ are independent uniform, $t$ uniform on $[-1,1]$, and $r,s,z$ have zero conditional average. In particular $\langle z\rangle=0$ by subtracting the site polynomial $a^2+b^2=(1+6t^2+t^4)/8$ from $L$. Integrating $t^2(a^2+b^2)$ gives $22/105$. The distinction between $tL$ and $tz$ matters. The former has zero bracket, whereas $\langle tz\rangle=-\langle t^5\rangle/8$. Since $\langle t(r+s+z)\rangle=\langle t(r-s)\rangle=0$,
$$
 \langle tr\rangle=\langle ts\rangle=\langle t^5\rangle/16.
$$
This proves (3) with the compensating terms included. The uncompensated table in the original version used an unwarranted cancellation.

For a direct check on the failure, in the original rows subtract $(c_{tr}+c_{ts})t^5/16$ from the printed polynomial, keeping the same mean bound. At $(t,x,y)=(1,0,-1)$ for 17 and $(1,1/17,-1)$ for 18 the resulting values are $-1917375/8$ and $-30022113144/83521$, respectively. Both pairs satisfy (2) with $K=N-17$. This refutes the old sign test with the corrected averages. It gives no feasible array at either size.

## 4. Nonnegative averages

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
Use $W_{l0}^{+}=J_{l,0}$. The extra kernels are
$$
 (W_{54}^-, W_{70}^+, W_{74}^+, W_{84}^+, W_{84}^-, W_{94}^+, W_{98}^+, W_{98}^-). \tag{4}
$$

Each bracket is nonnegative. To verify the signs, use the unitary action on the symmetric power of degree $2l$ of $\mathbb C^2$. Lift the $z$-rotation to $\operatorname{diag}(e^{-i\alpha/2},e^{i\alpha/2})$ and the $y$-rotation to the real planar rotation by $\beta/2$. These give the usual double cover, as seen by conjugation on the traceless Hermitian matrix with diagonal $(z,-z)$ and upper entry $x-iy$ in spatial coordinates. Opposite lifts act identically in even degree. Let $v_m$ be the normalized symmetric tensor with $l+m$ first and $l-m$ second factors. In the middle rotation its diagonal coefficient is
$$
 \sum_j(-1)^j\binom{l+m}j\binom{l-m}j
 \cos^{2l-2j}(\beta/2)\sin^{2j}(\beta/2)=d_{lm}(t).
$$
A rotation by $\pi$ about $y$ sends $v_m$ to $(-1)^{l-m}v_{-m}$. Therefore the two cross coefficients for $m,-m$ are $(-1)^{l-m}d_{lm}(-t)$, using the complementary angle and the even diagonal formula. Including the $z$ phases now gives the stated $W^\pm$ as diagonal coefficients for $(v_m\pm v_{-m})/\sqrt2$. Use $v_0$ for $J_{7,0}$. The ordered-pair sum is the squared norm of the sum of rotated vectors. The cosine multiples in (4) are $2x^2-1,2y^2-1$ and their double-angle polynomials, as implemented in `rot`.

## 5. Exclusion of 17

The following row is from the [maintainer's correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/11012#issuecomment-8213203681). Write $G$ for (3) without its constant, $\mu$ for its bracket vector without that constant, and $W$ for (4). Put
$$
 F=w\cdot\left(G+\frac{G(1,1,1)-17\mu}{16}\right)
   +p\cdot\left(W+\frac{\mathbf1}{16}\right),
$$

    w = (1978,3118,-5251,-10000,10000,1389,7843,8171,-709,-1427,-10000,-10000)
    p = (2182,359,284,145,163,111,39,51)

Every diagonal kernel in (4) is one. Removing the diagonal, the average of $G$ becomes $(17\mu-G(1,1,1))/16$ and the average of each kernel in (4) is at least $-1/16$. Hence the off-diagonal mean of $F$ is nonnegative. In contrast, $F<0$ on the entire locus $K=0$ by §6. This excludes 17.

## 6. Exact sign verification

Use Python 3.9 or later with assertions enabled. The checks use only integer and rational arithmetic.

Let $A_0=(21t-4)a$, $B_0=(21t+14)b$, $k=0$. First cover $|A_0|\ge |B_0|$ and substitute $x=(k-B_0 w)/A_0,\ y=w$. The second chart exchanges the roles of the variables and coefficients. The two coefficients have no common zero on $[-1,1]$, so the divisor on the active chart cannot vanish. The entire task on each square $-1\le t,w\le1$ is to prove $P>0$ wherever $G,H\ge0$, with
$$
 P=-A_0^4 F(t,(k-B_0 w)/A_0,w),\quad
 G=A_0^2-B_0^2,\quad H=A_0^2-(k-B_0 w)^2
$$
in the first chart. The square test may include extra points. The polynomial degrees before substitution are at most 9 in $t$ and at most 4 in total in $x,y$. Clearing four powers of a cubic gives bidegrees bounded by $(21,4)$ including $G,H$.

For each variable of degree bound $m$ use interpolation nodes $(2i-m)/(m+1)$ for $0\le i\le m$. None of the first-coordinate nodes is a pole. Under $u=(1+t)/2$ the univariate Lagrange polynomial for node $j$ is
$$
 \prod_{k\ne j}\frac{(m+1)u-k-1/2}{j-k}.
$$
The routine `transform` multiplies linear factors in the basis $u^i(1-u)^{d-i}$ and divides by $\binom mi$ upon completion. Tensor interpolation in `coeff` thus returns exact Bernstein arrays up to a positive common multiplier for each polynomial. Values at inactive poles need never be computed.

On a rectangle the polynomial lies between the extreme Bernstein coefficients. Accept the rectangle if the minimum coefficient of $P$ is positive or if all coefficients of $G$ or all of $H$ are strictly negative. Otherwise split alternately in the two coordinates at the midpoint, using de Casteljau subdivision. The factors of two in `bisect` clear a positive common denominator. Both closed children must pass. Reaching the depth guard without a certificate is an error.

The pairs (number of leaves, maximum depth) are $(34,7)$ and $(54,9)$, respectively. The independent interpolation tests at $22\times5$ other nodes agree up to a positive scale. Splitting in the reverse order gives 56 and 104 leaves. The accompanying `crosscheck.py` also checks the identities underlying the compensated table at 38 rational rotations. These finite diagnostics supplement the algebra in §3.

At size 18 the locus is $|K|=1$. The above exclusion uses $K=0$ throughout, and no conclusion for size 18 follows.
