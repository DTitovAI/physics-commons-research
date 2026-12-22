# No zero-energy return at the first chiral magic angle, for all real tunnelling strengths

Denis Titov (independent researcher). Partial solution to [PC-90610](https://openrsi.foundation/openrsi-physics/commons/p/PC-090610/), proposed by [Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4683).

## 1. Claim

For the exact three harmonics, phases and cell in PC-90610,

$$
 .583\le|\alpha|\le .589,\qquad \lambda\in\mathbb R\setminus\{0\}
 \quad\Longrightarrow\quad \exists k:\ 0\notin\operatorname{Spec} H_k(\alpha,\lambda).
$$

In particular $\mathcal F(\alpha_\star)=\{0\}$ at the first positive chiral magic parameter and its negative. The proof of the exclusion works over the whole stated interval. It also gives a necessary scalar equation at other parameters (Section 4). The universal assertion for **every** simple real magic parameter remains open in this submission.

[Huang and Stubbs, Propositions 2.3 and 2.5 and Theorem 2.4](https://arxiv.org/abs/2608.31147v1) give the small-coupling exclusion and a locally finite candidate set for a fixed simple parameter. The present argument removes all candidate nonzero real couplings in the above window. It uses an inverse at large complex momentum separation, without smallness of the fixed tunnelling strength. The calculation is specific to the stated profiles.

For the first-angle identification use [Becker, Humbert and Zworski, Theorem 3](https://arxiv.org/abs/2208.01620). To compare their (1.2) with this question, take their coordinate $z'=iKz$. Their first harmonic becomes $\sum\omega^j\exp(i\langle z,\omega^j K\rangle)$ and $P_z=-iK P_{z'}$. Thus both terms of the chiral block have common factor $-iK$. Their fundamental translations $4\pi i\omega^j/3$ correspond to our $\omega^j$. Our layer characters on these generators are $(\omega,\bar\omega)$ and theirs are $(\bar\omega,1)$, differing by a common character. Multiplication by a plane wave accounts for this by a shift of the free momentum. Hence the chiral flatness and multiplicity statement transfers. Theorem 3 locates a minimal positive real magic parameter with multiplicity two of the flat band pair in $(.583,.589)$. The sign change of $\alpha$ just conjugates by the layer sign matrix in both blocks and simultaneously reverses $\lambda$.

## 2. Two centers in Fourier space

Divide by $K$ and write $c=\lambda/K,\ L=c^2$. Use the complex Fourier labels in units of $K$. The reciprocal lattice in these units is $\{a+b\omega:a+b=0\bmod 3\}$ by testing its two generators. Layer one consists of $a+b=2\bmod 3$, layer two of $a+b=1\bmod 3$. Write $s_r=1,-1$ respectively. Each site $r$ has neighbors $r-s_r d$ for $d=1,\omega,\omega^2$. Denote by $A$ the first chiral block $D_\alpha/K+1$. Its diagonal is $p_r=r+1$ and each edge has coefficient $-i\alpha d$ in both directions. Let $B=A^*$ and keep $W$ for the real unit edge adjacency. In these Fourier coordinates $A^t=A,\ B=\bar A$ where $t$ denotes **bilinear transpose**. All spaces below use the $L^2$ Fourier norm, with first-order domain $H^1$.

One zero mode everywhere on the physical momentum plane would imply singularity for **all** independent complex shifts in the two chiral blocks. Indeed the family is Fredholm of index zero by the diagonal principal part and compact lower-order perturbations. Near any point, split off a finite kernel and cokernel to test singularity by a holomorphic finite determinant. On the physical plane the shifts are complex conjugates, a totally real uniqueness set (take complexifications of the two real coordinates). Thus singularity holds in an open set, and then everywhere by analytic continuation along complex lines, by the same local determinant test.

For positive $G\in3\mathbb Z$, set $\tau=1/G$ and take the shifts, in units of $K$, equal to $1+3\tau L$ and $1+G-3\tau L$ respectively. With the two equations interchanged, the operator is

$$
 \mathcal H=\begin{pmatrix} A+3\tau L&cW\\cW&B+\tau^{-1}-3\tau L\end{pmatrix}.
 \tag{1}
$$

Let $e$ denote the coordinate at $r=-1$, $\Pi=I-ee^t$. Assume the deleted operator $\Pi A\Pi$ on the complement is invertible and write $R$ for its inverse extended by zero. This is verified throughout the stated positive interval in Section 5. The inverse is compact on $\ell^2$ and maps smooth vectors to smooth vectors by the diagonal equation and bounded shifts. Retain $e$ in block one and the coordinate at $-1-G$ in block two. The compression of (1) to the remaining coordinates has inverse bounded on $\ell^2$ uniformly as $G\to\infty$ for fixed $c$.

To see this, after deleting the respective coordinate, the two diagonal inverses are norm-close to $R$ and to a translate by $-G$ of $\bar R$, by a scalar perturbation of order $|\tau|$. Extend both inverses by zero. Their product with $W$ between them tends to zero in norm in either order. This follows by approximating both compact operators by finite Fourier matrices and using the finite range of $W$. After diagonal preconditioning the remaining off-diagonal matrix is bounded with square tending to zero. This gives the asserted uniform inverse. Elliptic regularity, or just each diagonal equation at the fixed $G$, gives the required domain. No small norm of either uncompressed inverse is assumed.

## 3. A scalar gauge and a fourth-order calculation

Let $P_0$ be the diagonal Fourier multiplier by frequency in units of $K$, also acting on periodic scalar functions. We have $W^2=|V|^2 I$, with constant Fourier coefficient 3. Choose the zero-mean scalar trigonometric polynomial $h$ with $P_0h=|V|^2-3$. Define $b=P_0^*h-3$ as a scalar multiplier. Its coefficients are $-3$ at zero and $\bar g/g$ at each of the six differences $g=d-d'\ne0$ of the unit directions. Hence $b^t=b$ in the Fourier basis.

Conjugate (1) by multiplication by $\exp(\tau L h)$ on both components (inverse on the left). The first diagonal becomes $A+\tau L W^2$, the second becomes $\tau^{-1}+B+\tau L b$. To construct a smooth approximate column with first component $x$, choose the second component as $-c$ times

$$
 [\tau-\tau^2 B+\tau^3(B^2-Lb)+\tau^4(-B^3+L(Bb+bB))+\tau^5 C_5]Wx .
$$

Choose $C_5$ by canceling the coefficient of $\tau^4$ upon left multiplication by the second diagonal, i.e. $C_5=-B(-B^3+L(Bb+bB))-Lb(B^2-Lb)$. This is a finite identity on smooth vectors. There is no expansion in operator norm of an unbounded derivative. For $x$ a fixed smooth polynomial in $\tau$, the second residual is $O(\tau^5)$ in $\ell^2$. The first residual through degree four is
$$
 (A+\tau^2 T_2+\tau^3 T_3+\tau^4 T_4)x,
$$
$$
 T_2=L WBW,\quad T_3=L^2WbW-LWB^2W,\quad
 T_4=LWB^3W-L^2 W(Bb+bB)W.
$$

Put $u=e-RAe$. It has central coefficient one, $\Pi Au=0$ and $Au=\sigma e$. At a magic parameter $\sigma=0$, because the compressed part is invertible. Take $x=u+\tau^2 x_2+\tau^3x_3+\tau^4x_4$ with
$$
 x_2=-RT_2u,\quad x_3=-RT_3u,\quad x_4=-R(T_4u+T_2x_2).
$$
The first residual equals $e$ times the polynomial
$$
 \sigma+\tau^2u^tT_2u+\tau^3u^tT_3u+
    \tau^4u^t(T_4-T_2RT_2)u
 \tag{2}
$$
up to $O(\tau^5)$. Here $u^tA x_j=0$ by transpose symmetry. The complex transpose is essential.

If any coefficient of (2) is nonzero, let the first be $a\tau^j$, $j\le4$. Undo the bounded scalar gauge. The resulting column has residual $a\tau^j(e,0)+O(|\tau|^{j+1})$, since the gauge differs from identity by $O(|\tau|)$. Cancel its complementary residual exactly with the uniform inverse of Section 2. The effect on retained rows is $O(|\tau|^{j+1})$ because the diagonal terms do not connect distinct coordinates and all hopping is bounded. For the other column, translate the second center to the origin of the first calculation and swap components. This gives precisely the Fourier entrywise conjugate of (1) at parameter $-\tau$ (the lattice translation is real and $W$ has real entries). We obtain likewise leading residual $\bar a(-\tau)^j$ on the second retained coordinate. The two reduced residual columns therefore span the retained rows for large $G$. Together with the complementary inverse this proves surjectivity and hence invertibility. In particular a single physical flat band would require **all** coefficients in (2) to vanish.

## 4. The scalar obstruction

Write $z=Wu,\ t=WBz$. The fourth coefficient equals $L(C_0+LC_1)$ where
$$
 C_0=z^t B^3 z,\qquad C_1=-2z^t b B z-t^t R t .
$$
Thus whenever the deleted inverse exists and $(C_0,C_1)\ne(0,0)$, there is at most one possible positive value of $L$ for return. Both real parts will be strictly negative in our interval. The analytical criterion itself requires no restriction on the size of $\alpha$.

The exceptional set where the deleted inverse fails or $C_0=0$ is discrete in the finite real $\alpha$ line. Indeed the deleted diagonal is invertible at zero and the perturbation is relatively compact. Continue $B$ by using its real-parameter coefficients linearly in complex $\alpha$. The analytic Fredholm theorem makes the inverse meromorphic, also for each Sobolev order by the same argument and regularity. The formula for $C_0$ is meromorphic and the computation below shows it is nonzero somewhere. This observation alone does not control which higher magic parameters may lie in the exceptional set. No absence is inferred from discreteness alone.

## 5. Infinite-matrix error bounds for the calculation

For reproducibility, **check.py** uses only Python integer and rational arithmetic. Here are all conventions and the tail proof.

Conjugate each layer block by $J_0=\operatorname{diag}(1,i)$, using $J_0^{-1}$ on the left. Denote the new operators by primes. The pairing is now $[v,w]=v^t Jw$ with $J=\operatorname{diag}(1,-1)$. The edge from $r$ in $A'$ is $-s_r\alpha d$, in $B'$ it is $s_r\alpha\bar d$. Write $W'=iW_0$ with real edge $-s_r$ in $W_0$. Define
$$
 U=J_0^{-1}u,\quad Z=W_0U,\quad Y=B'Z,\quad C=W_0Y,\quad X=R'C .
$$
Then
$$
 C_0=-[Y,B'Y],\qquad C_1=2[bZ,Y]-[C,X]. \tag{3}
$$

For deletion at $r=-1$ write $D_p$ for the remaining diagonal $p_r$. Its inverse has norm at most one. On $\ell^1$ put $F=-D_p^{-1}\Pi(A'-D_p)\Pi$ on the complement. For $|\alpha|\le .6$, $\|F\|_1\le1.8$. For $|p_r|\ge5$ the column sum of the absolute two-step paths is at most $9(.6)^2/(4\cdot3)$. For the remaining columns **check_inverse** enumerates every site ($|p_r|<5$ implies both integer labels are within $[-10,10]$). Each target factor $.6/|p|$ is bounded above using an integer square root and rounding up to millionths. The program obtains $\|F^2\|_1\le.91$. Consequently $\|R'\|_1\le(1+1.8)/(1-.91)<32$. This also proves invertibility on the deleted $\ell^2$ space. Its Fredholm index is zero and every kernel vector is smooth by iterating the diagonal equation, so would belong to $\ell^1$.

For $\xi=\alpha/.6$ construct finite trial polynomials $\widehat U,\widehat X$ in $\xi$, with coefficients on the Eisenstein lattice divided by $S=10^{30}$ and $5S$ respectively. The first has the required central coefficient, the second zero there. Generate by solving coefficients through degree 62 with rounding. Reapply all operators exactly, keeping every output site and degree, including beyond the trial supports. Put hats on $Z,Y,C$ for their exact images from $\widehat U$. For
$$
 M_j(v)=\sum_r(1+|p_r|)^j |v_r|,
$$
sum absolute coefficient bounds using $|x+y\omega|\le|x|+|y|$, valid uniformly for $|\xi|\le1$. The script checks
$$
 M_1(\Pi A'\widehat U)<10^{-18},\qquad
 M_0(\Pi(A'\widehat X-\widehat C))<10^{-18}.
$$
It also checks $M_0<1000$ for the six trial vectors $\widehat U,\widehat Z,\widehat Y,B'\widehat Y,\widehat C,\widehat X$.

Indeed for the error $d_U=U-\widehat U$, $M_0(d_U)\le32\cdot10^{-18}$. For $j=1,2$ the diagonal equation bounds
$$
 M_j(d_U)\le (1+1.8\cdot 2^{j-1})M_{j-1}(d_U)+10^{-18},
$$
so $M_1<10^{-16}, M_2<5\cdot10^{-16}$. Each edge changes $|p|$ by at most one, so $M_j(W_0v)\le3\cdot2^j M_j(v)$ and $M_j(B'v)\le(1+1.8\cdot2^j)M_{j+1}(v)$. In particular the $M_0$ errors for $Z,Y,B'Y,C$ are at most $10^{-16},2\cdot10^{-15},10^{-13},6\cdot10^{-15}$ respectively. The error in $X$ is below $2\cdot10^{-13}$ by the inverse bound. With $\|b\|_1\le9$ and $|[v,w]|\le M_0(v)M_0(w)$, each error in (3) is below $10^{-7}$.

Finally **pair** computes twice the real part of a bilinear polynomial in integer units. The first denominator is $2\cdot125S^2$, the second $2\cdot25S^2$, accounting for the factor 5 in each application of **apply**. Translate each scalar polynomial to $\xi=586/600$, adding the sum of absolute higher coefficients times $(3/600)^j$ to its constant term. The two upper bounds are strictly below $-1/50$ and $-1$ respectively. The errors above preserve both signs. This proves the exclusion, including arbitrarily large fixed real tunnelling by taking $G$ sufficiently large after fixing that strength.

Run **python3 -I -B check.py** here. The saved **checks.txt** gives the integer bounds. The analysis in Sections 2–4 transfers these estimates to the continuum, so no fixed finite cutoff of the Hamiltonian is treated as exact.
