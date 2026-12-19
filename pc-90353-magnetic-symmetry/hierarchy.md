# Reduction to a common Laurent polynomial

This part makes explicit the inputs from Sections 2, 4 and 6 of [Zhang and Cui](https://github.com/DelicateNorman/magnetic-mirror-integrals/blob/ba4892d84eceeb2458529fbdd5f541f6401192f4/proof.md). We use their arguments for any finite number of distinct positive eigenvalues, stopping at the first two nonzero levels in the angular momentum expansion. Notation is as in [the main proof](proof.md).

## Compatibility

Subtract multiples of powers of $pq$ to ensure the highest homogeneous term $T$ of velocity degree $N$ is not a multiple of such a power. This preserves the nonconstant scalar term. Put $L=zq-wp,\ R=p\partial_p-q\partial_q,\ J=z\partial_z-w\partial_w,\ E=z\partial_z+w\partial_w$. Since $(p\partial_z+q\partial_w)T=0$,
$$
 T=\sum_{j=0}^N L^j P_j(p,q)
$$
with constant homogeneous $P_j$ of degree $N-j$. Indeed at any center, each homogeneous position Taylor term of degree $j$ is a multiple of the centered $L^j$ over the field of rational velocity functions. The multiple is polynomial since the pure powers $q^j,(-p)^j$ have no common factor. Thus $j\le N$ and translation back gives the formula.

For $Q^*=Q(\partial_w,-\partial_z)$ we have for each individual mode
$$
 (R P_j)^* B_i+(j+1)P_{j+1}^* J B_i=0,\qquad P_{N+1}=0. \tag{H1}
$$
Here is the coefficient check. Apply $a p^k q^l\mapsto\partial_w^k(-\partial_z)^l a$ at degree $N$ of (1). The transport side cancels by commutation. On the rotation side, suppressing $i$, the result on one mode is the sum of the left sides of (H1) multiplied on the left by $(-1)^j(E+N+1)^{\underline j}$, where the superscript denotes falling factorial. Indeed for $P_j=p^kq^l$ and a position monomial $z^a w^b$ the extra coefficient after the common sign and $P_j^*$ derivatives is
$$
 \sum_{h=0}^j {j\choose h}(k-l+2h-j)(a+1)_{j-h}(b+1)_h
 =(k-l)(a+b+2)_j-j(a-b)(a+b+3)_{j-1}.
$$
The parentheses with lower index denote rising factorials, with the second term dropped at $j=0$. This is the binomial convolution obtained by multiplying the two negative binomial series, using $h{j\choose h}=j{j-1\choose h-1}$ in the weighted sum. The output degree is $a+b-N+j$. If either derivative in $P_j^*$ overshoots, the corresponding output is zero. These polynomial tests prove the differential operator identity locally at every point.

Each bracket before multiplication by the falling factorial is an eigenfunction of $D=\partial_z\partial_w$ at $\lambda_i=\rho_i^2$. On such an eigenfunction $f$,
$$
 (D-\lambda_i)H(E) f=\lambda_i(H(E+2)-H(E))f.
$$
Consequently each mode's sum belongs to $\ker(D-\lambda_i)^{N+1}$. These spaces are in direct sum by coprimality, so every mode's sum vanishes. Repeated finite differences isolate the highest remaining bracket with multiplier $(-2\lambda_i)^j j!\ne0$. Descend in $j$ to obtain (H1).

## If a homogeneous multiplier annihilates all modes

A common nonzero homogeneous constant-coefficient annihilator $Q^*$ forces a finite exponential polynomial. For degree $m$, compose with $\partial_z^m$ and use $\partial_z\partial_w=\lambda_i$ to obtain a nonzero ordinary constant-coefficient operator in $z$ on each mode. The powers are distinct and $\lambda_i\ne0$. Interchanging $z,w$ gives the other ordinary equation. Expanding first in a basis for one equation and then in a basis for the other gives finite sums of polynomials times $e^{\alpha z+\beta w}$ with $\alpha\beta=\lambda_i$ by comparison of top polynomial parts.

For clarity, the exponential argument in Section 4 of the cited note rules this out without symmetry. Group equal $\alpha$ as $b_\alpha=e^{\alpha z}C_\alpha(z,w)$ with $C_\alpha$ polynomial in $z$ over holomorphic germs in $w$. Group the primitive $V$ accordingly as $V_\alpha$. Write
$$
 r_\alpha=V_{\alpha,w}/b_\alpha,\qquad l_\alpha=b_{\alpha,z}/b_\alpha.
$$
These are rational in $z$ over meromorphic germs. At infinity $V_\alpha/b_\alpha\to1/\alpha$, $r_\alpha$ is bounded and $l_\alpha\to\alpha$. In $\mathcal D$ the diagonal is $-b_\alpha^2\partial_z r_\alpha$. The mixed term for distinct indices $a,b$ is
$$
 b_a b_b[(r_a-r_b)(l_b-l_a)-\partial_z r_a-\partial_z r_b].
$$
This follows from $b_{\alpha,w}=\partial_z(r_\alpha b_\alpha)$.

Choose a generic real linear weight on the exponent plane, with strictly positive maximum $M$ at $*$. Distinct exponentials are independent over these rational functions, by clearing denominators and applying powers of $\partial_z-\alpha$ to eliminate other terms. The top weight $(n+1)M$ in (2) gives
$$
 c'(w)(V_*/b_*)l_* - nc(w)\partial_z r_*=0 .
$$
Taking the rational limit gives $c'=0$, then $\partial_z r_*=0$. The maximum weight in $\mathcal D$ can now be at most $M$, since a larger one would give a unique top product with $P_V$ above the maximum $nM$ for $P_w B_z$. If a positive-weight group differs from $r_*$, let $b$ be the heaviest such group. The mixed term for $*,b$ is uniquely heaviest among pairs that could contribute. Dividing its bracket by $r_*-r_b$ gives the nonzero difference of the two exponents. Indeed the derivative part becomes a logarithmic derivative of a nonzero rational function, which tends to zero at infinity. This contradicts the bound on the weight. Thus all positive-weight groups share the same $z$-independent ratio.

Any two exponents off opposite rays can be given simultaneous positive weight. Unless all lie on one line through zero, a third ray links opposite rays as well. Then $B_w=r(w)B_z$ and reality gives $|r|=1$ on an open set, hence $r$ is constant and the field has a translation symmetry. In the collinear case each occupied ray sum is itself real on the real slice because conjugation pairs $(\alpha,\beta)$ with $(\bar\beta,\bar\alpha)$ and $\alpha\beta>0$. Each ray has a constant ratio by the same argument. Comparing the top polynomial terms gives that ratio as $\beta/\alpha=e^{-2i\arg\alpha}$, identical on both rays. This again yields a translation.

## Remaining symbol

In the absence of symmetry let $a$ be maximal with $P_a\ne0$. By (H1) and the preceding exclusion $R P_a=0$, so $P_a=c_0(pq)^d$ and $a>0$. Set
$$
 U=P_{a-1}/(aP_a),\qquad G(t)=U(t^{-1},-t).
$$
At $j=a-1$ divide (H1) by $aP_a^*$, invertible on each mode because $pq$ represents $-\lambda_i$. This gives $J B_i+(R U)^* B_i=0$. The Laurent operator acts by substituting $\partial_w,-\partial_z$ and using the same inverse on the eigenspace. Each monomial in $U$ has total degree one. On the pair $(\rho_i/t,-\rho_i t)$ its value is $\rho_i$ times its value at $(1/t,-t)$, and $R U$ evaluates to $-\rho_i tG'(t)$. The symbol $t^k$ corresponds to $D_{i,k}$ in (3). This is an operator identity since one can reduce every mixed derivative by $\partial_z\partial_w=\lambda_i$. Thus (3) follows.

Finally on the real velocity slice conjugation sends $L$ to $-L$, hence $P_j$ to $(-1)^jP_j$. The function $U$ is purely imaginary on conjugate velocity pairs. For $|t|=1$ the pair $(1/t,-t)$ is $i$ times such a pair, hence $G$ is real there. Its powers are odd and its extreme coefficients are conjugate. If $G$ is zero or has only powers $\pm1$, $U$ is zero or linear. Taking the real part of $i(J+(RU)^*)$ on real positions then gives a rotation generator plus a constant translation annihilating $b$. This contradiction proves $r\ge3$.
