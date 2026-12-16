# A sharp quarter bound for heralded controlled sign with local direct transmission or a one-way coupling

Denis Titov · Independent researcher

[Problem 92](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-bellpair) · [Checks](README.md)

## 1. Results

Use a static passive interferometer, two dual-rail data inputs A and B and a normalized two-photon ancilla initially in modes disjoint from the data. All other inputs are vacuum. Retain fixed pairs of output modes $R,T$ and measure photon number in the remaining modes $H$. For each successful two-photon record the output, including the absence of leakage, must equal a scalar times CZ followed by local unitaries which can depend on the record. Write the one-photon maps as

$$
 A_i\longmapsto x_i+f_i,\qquad B_j\longmapsto y_j+g_j,\qquad
 x_i,y_j\in R\oplus T,\quad f_i,g_j\in H,\quad i,j=0,1.
$$

The four columns are orthonormal. Direct transmission refers solely to their components in $R\oplus T$.

**Theorem A.** If $x_i\in R$ and $y_j\in T$ for both bits, the total success probability is at most $1/4$.

**Theorem B.** Suppose only that $y_j\in T$ for both bits. The **sum over successful records for which the two clicked rows restricted to A have rank at most one** is at most $1/4$. In particular this bounds the entire gate if one A input superposition is never detected. Exchanging the two sides gives a second version. The two subset bounds cannot be added to claim a quarter for their union.

Both bounds are attained using a single Bell pair. Neither bound requires the two data photons to feed disjoint detectors. Arbitrary finite dimension, complex entries, same-mode detections, joint detection and a different local output basis on each branch are allowed. The [project card](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-bellpair) already reports a formal universal bound for the specific Bell input. We do not reproduce that proof. Our extension trades restrictions on transmission for freedom to choose the ancillary state. [Pittman, Jacobs and Franson](https://arxiv.org/abs/quant-ph/0107091) give the known success probability. The results sought here concern upper bounds on whole families of networks.

## 2. One branch

Use creation polynomials with distinct monomials orthogonal and squared monomial norm equal to the product of the occupation factorials. Multiplication of vectors in disjoint output blocks agrees with tensor product. For a vector $w$, write $a_w$ for the adjoint of multiplication by $w$. Split the output ancilla polynomial, of norm one, orthogonally into
$$
 D+Z_R+Z_T+C_{RR}+C+C_{TT}.
$$
Here $D$ is in the two-detector sector, $Z_R,Z_T$ have one detector photon and one in the indicated block, and $C$ has one in each retained block. Write $Z=Z_R+Z_T$ and $C_*=C_{RR}+C+C_{TT}$. For any normalized detector occupation $h$ with two photons, contract only the detector variables and put
$$
 d=\langle h,D\rangle,\quad p_i=\langle h,f_iZ\rangle,\quad
 q_j=\langle h,g_j Z\rangle,\quad E_{ij}=\langle h,f_i g_j\rangle.
$$
Suppress the dependence on $h$. For a successful record with $P_h=|\alpha|^2>0$ the identity for the entire retained polynomial is
$$
 d x_i y_j+p_i y_j+x_i q_j+ E_{ij} C_*
 =\alpha(-1)^{ij}r_i t_j . \tag{1}
$$
The $r_i$ and $t_j$ are orthonormal bases of $R$ and $T$. This normalization includes the factor for double clicks in one mode. Zero branches may be discarded.

Let $F,G$ be the two by two matrices with columns $f_i,g_j$ restricted to the two clicked rows, repeating a row for a bunched click. Thus $E$ is $F^{\mathsf T}JG$ divided by the square root of the detector occupation factorial, where $J$ interchanges the two rows. The vectors $p_i$ are linear combinations of the two detector slices of $Z$ with coefficients given by the swapped rows of $F$ and the same divisor. Likewise for $q_j$.

**A restriction even with arbitrary crossing.** At either clicked row, at least one of its restrictions to A and B has at most one nonzero coordinate. Otherwise take a superposition on each input vanishing at that row. Both have full support. Now $E$ evaluated on these inputs is zero and the two one-detector transfers are multiples of a common linear form. The left side of (1) is a quadratic in at most three linear forms, of symmetric matrix rank at most three. The right side has rank four because the off-diagonal two by two block is a Hadamard sign matrix scaled by invertible diagonal and unitary matrices. This is impossible.

Neither response can have rank zero. For example if $F=0$ the output always factors as $x(u)$ times another linear form for arbitrary input superpositions $u,v$, contradicting the same rank-four test. If $F$ has rank one, its kernel must be a computational axis by using a kernel input and a full-support opposite input. Call this bit $\bar i$ dark and the other bit $i$ active. In (1) the two dark outputs have the same nonzero linear divisor $x_{\bar i}$. Their only common linear factor up to scale is $r_{\bar i}$. Thus $x_{\bar i}=a r_{\bar i}$ after rephasing, $a>0$, and the two
$$
 B'_j=d y_j+q_j
$$
belong to $T$, are orthogonal and have length $\sqrt{P_h}/a$. The analogous statements apply to $G$ of rank one. All ranks below refer to the ordered pair of response ranks.

**Ranks (1,1).** Let $b=\|y_{\bar j}\|$ for the dark B bit. The dark-dark identity implies $d\ne0$ and $P_h=|d|^2a^2b^2$. Rephase the two bases so that the coefficient of each of the three outputs containing a dark bit is $dab$. This is possible with the dark basis vectors fixed by their transmissions, and leaves $-dab$ for the active pair since the sign cross ratio is negative. Only $E_{ij}$ can be nonzero. Write
$$
 M=a r_i-x_i,\qquad N=b t_j-y_j.
$$
The two singly active equations and the last equation now read
$$
 p_i=dM,\quad q_j=dN,\qquad E_{ij}C_*=d(MN-2ab r_i t_j). \tag{2}
$$

**Ranks (1,2) when $y_j\in T$.** The dark equation gives $q_j^R=0$. Since $G$ is invertible, both relevant slices of $Z_R$ vanish, hence also $p_i^R=0$. The only possible nonzero row of $E$ is row $i$ and that row is nonzero. In particular $C_{RR}=0$. Projecting (1) to $RT$ gives
$$
 E_{ij} C=(s_j a r_i-x_i^R)B'_j,\qquad s_0=-s_1\in\{1,-1\}
 \tag{3}
$$
after a phase choice for $r_i$. Both right sides cannot vanish, nor can they be nonzero multiples of each other since the two $B'_j$ are orthogonal. Consequently $C\ne0$, exactly one $E_{ij}$ is nonzero, $x_i^R$ equals $\pm a r_i$ and
$$
 |E_{ij}|^2\|C\|^2=4P_h.
$$
The A to R block is $a$ times a unitary. There is a reflected statement for (2,1) when $x_i\in R$.

**Ranks (2,2) under Theorem A.** Now $E$ is invertible. The $RR$ equation is $x_i q_j^R+E_{ij}C_{RR}=0$. If the matrix $X$ of $x_i$ is singular, contract with a nonzero kernel vector to get $C_{RR}=0$. If it is invertible the two products for a fixed $j$ with $q_j^R\ne0$ would be independent, which is impossible. Again $C_{RR}=0$. If $X\ne0$ this forces all $q_j^R$ and hence all $p_i^R$ to vanish. The reflected statements hold for $Y$ and $TT$.

The logical map would therefore equal a product plus the rank-at-most-one map $E_{ij}C$. If both transmissions are nonzero the product is $dX\otimes Y$. If either vanishes it is $p^R\otimes Y$ or $X\otimes q^T$ as appropriate. This is impossible. The product must have rank at least three, so both factors are invertible. In the output bases of (1) every off-diagonal block of the product must have rank at most one. Thus its first factor is diagonal, and interchanging tensor indices shows that the second is diagonal as well. The remainder is diagonal and has exactly one nonzero entry since CZ is not a product. This contradicts invertibility of $E$.

## 3. Resource inequalities

All sums over *all* detector occupations use an orthonormal two-photon basis. In particular
$$
 \sum_h |d|^2=\|D\|^2,\qquad
 \sum_h |E_{ij}|^2=\|f_i\|^2\|g_j\|^2+|\langle f_i,g_j\rangle|^2\le1 .
 \tag{4}
$$
The last inequality also follows by projecting the normalized product of the original orthogonal one-photon columns. For any block $V$ of the retained space,
$$
 \sum_h\|p_i^V\|^2=\|f_i\|^2\|Z_V\|^2+\|a_{f_i}Z_V\|^2,\qquad
 a_{f_i} Z_V=-(a_{x_i} C_*)^V. \tag{5}
$$
The first equality follows from the creation and annihilation commutator. The second follows by annihilating the output ancilla in the entire A column, which gives zero by input orthogonality, then projecting. The corresponding identity holds for $q_j$.

Here is a useful consequence. If $x_i=u e$ for a fixed unit direction $e$ in $R$, projecting (5) onto $e$ gives
$$
 \sum_h |\langle e,p_i\rangle|^2\le z^2+|c_e|^2,\qquad
 z=\|Z_{\mathbb C e}\|,\quad c_e=\langle e^2/\sqrt2,C_{RR}\rangle . \tag{6}
$$
In fact the extra term in (5) is bounded by both $(1-|u|^2)z^2$ and $2|u|^2|c_e|^2$. Use the former for $|u|^2\ge1/2$ and the latter otherwise. Taking the entire block instead gives the bound $\|Z_R\|^2+\|C_{RR}\|^2$ when $x_i\in R$, since annihilation by a unit vector on two photons has norm at most $\sqrt2$.

## 4. Proof of Theorem A

First suppose $C_{RR}=C_{TT}=0$. Put $h_X=\sum_i\|f_i\|^2=2-\|X\|_F^2$, and define $h_Y$ similarly. They are positive if there is success. Write $w=1/h_X$, $v=1/h_Y$. The total over successful branches of
$$
 L_h=|d|^2+w\sum_i\|p_i^R\|^2+v\sum_j\|q_j^T\|^2+
 wv\sum_{i,j}|E_{ij}|^2\|C\|^2
$$
is at most one by (4) and (5). Indeed every $f_i$ is orthogonal to every $g_j$, and the annihilation terms used here vanish.

At ranks (1,1), $w\ge a^2$ since $a^2 h_X\le a^2(2-a^2)\le1$, and likewise $v\ge b^2$. With $m=\|M\|$, $n=\|N\|$ in (2), the reverse triangle inequality yields
$$
 L_h/|d|^2\ge 1+a^2m^2+b^2n^2+a^2b^2(2ab-mn)^2
 =4a^2b^2+(am-bn)^2+(1+abmn-2a^2b^2)^2.
$$
At ranks (1,2), apply weighted Cauchy-Schwarz to $B'=dY+q^T$ in the Frobenius norm. The first and third terms of $L_h$ together are at least
$$
 \|B'\|_F^2/(\|Y\|_F^2+1/v)=P_h/a^2.
$$
By (3), the last term is at least $4wvP_h\ge P_h/(1-a^2)$ since $h_X=2(1-a^2)$ and $h_Y\le2$. The two bounds add to at least $4P_h$. The case (2,1) follows by interchange.

Next suppose a same-block sector is nonzero. On **every** (1,1) branch, $M\in R$, $N\in T$, hence (2) forces $E_{ij}=0$ and $MN=2ab r_i t_j$. Thus $M,N$ point along $r_i,t_j$ and $mn=2ab$. If such a branch exists, the columns of $X$ are orthogonal, as are those of $Y$. For either matrix fix orthogonal unit directions along the columns, using the orthogonal complement for a zero column. These directions work up to phase on all such branches. Charge
$$
 a^2\|p_i^R\|^2+b^2\|q_j^T\|^2
 =|d|^2(a^2m^2+b^2n^2)\ge4P_h .
$$
By (6), summing over both active labels costs at most $\|Z_R\|^2+\|C_{RR}\|^2+\|Z_T\|^2+\|C_{TT}\|^2$. The two normalized double occupations on either side are orthogonal.

If a (1,2) branch also occurs, (3) forces $C_{RR}=0$, $C_{TT}\ne0$, excluding (2,1). On such a branch the $TT$ equation reads
$$
 p_i^T y_l+ E_{il} C_{TT}=0\quad(l=0,1).
$$
Thus $p_i^T\ne0$, $y_j\ne0$, $y_{\bar j}=0$. The nonzero column fixes $j$ across all (1,2) branches. Also $C$ points along the product $x_i t_j$ by (3), so the orthogonal nonzero columns of $X$ fix $i$. By (3) and (4) all these branches together cost at most $\|C\|^2$ for four times their probability. This sector has not been charged. The reflected case is identical. This proves Theorem A.

## 5. Proof of Theorem B

If there is no crossing, use Theorem A. Otherwise, for any counted branch the dark A column belongs entirely to $R$ after projection to the retained modes. Thus the active label $i$ is common to all counted branches. Put
$$
 x=x_i,\ U=x_i^T\ne0,\quad L=\|x\|^2,\quad u=\|U\|^2,\quad c=1-L>0 .
$$
Every counted record has ranks (1,1) or (1,2). In the former case (2) gives
$$
 E_{ij} C_{TT}=-d U N,\qquad E_{ij} C=d(M^R N-2ab r_i t_j).
 \tag{7}
$$
It follows that $E_{ij}\ne0$ since $UN=0$ would imply $N=0$, contradicting the second equation if $E_{ij}=0$. Thus $C_{RR}=0$ here too.

**If both active B labels occur among (1,1) records, each dark transmission obeys $b^2\le1/2$.** Then both columns of $Y$ are nonzero. When $C_{TT}=0$, both transfers $N$ vanish, so the columns are orthogonal and (7) would give incompatible directions for $C$. Otherwise every $N$ is a nonzero multiple $\lambda n$ of the same vector $n$ by injectivity of multiplication by $U$. Normalize $n$ to unit length. From (7), $E_{ij}/(d\lambda)$ is constant. Consequently
$$
 (a r_i-x^R)n-2a r_i (y_j+\lambda n)/\lambda
 =-x^R n-a r_i(n+2y_j/\lambda)
$$
is fixed. The vector $r_i$ lies in a fixed line perpendicular to $x_{\bar i}$ in $R$, with a possibly different unit phase on each branch. Hence there exist a fixed vector $v\in T$ and unit phases $\omega_j$ such that, choosing one record of each label,
$$
 2y_j=\lambda_j(\omega_j v-n),\qquad
 2 b_j t_j=\lambda_j(\omega_j v+n),\qquad b_j=\|y_{\bar j}\|.
$$
The two orthogonalities $t_0\perp y_1$, $y_0\perp t_1$ give, upon addition after dropping scalar factors, $\bar\omega_0\omega_1\|v\|^2=1$. Thus $v$ is unit and the phases agree. The columns are parallel. Moreover $\|y_j\|/b_j$ is common and the two ratios are reciprocals, so $\|y_0\|=\|y_1\|$. The contraction $Y$ gives $2b_j^2\le1$. This argument does not assume orthogonality of the retained columns on different branches.

**Budget.** For all (1,1) records together, $\|q_j^T\|^2$ may be charged to $\|Z_T\|^2+\|C_{TT}\|^2$ when the active label $j$ is unique, by (6) in its full-block version. Regardless of the labels, across all records we can charge $\frac12\sum_j\|q_j^T\|^2$ to the same budget by averaging the two bounds. As always, $|d|^2$ is charged to $\|D\|^2$.

For a (1,1) record put $m=\|M^R\|$ and $n'=\|N\|$. With $0<\rho\le1$ and $k\ge\rho$, the cost
$$
 |d|^2+\|p_i^R\|^2+\rho\|q_j^T\|^2+k |E_{ij}|^2\|C\|^2
 \ \ge\ |d|^2 \big(1+m^2+\rho(n')^2+\rho(2ab-m n')^2\big)
 \ \ge\ |d|^2\,4\sqrt{\rho}\,ab
 \tag{8}
$$
follows from (7). The last difference inside the parentheses is $(m-\sqrt{\rho}\,n')^2+(1+\sqrt{\rho}\,(m n'-2ab))^2$. Thus $\rho=1$ suffices always and $\rho=1/2$ suffices if $a^2b^2\le1/2$.

If $L\ge1/2$, charge $\|p_i^R\|^2$ to $\|Z_R\|^2$ since the total is at most $2c\|Z_R\|^2$. Also
$$
 \sum_{h,j}|E_{ij}|^2=c(2-\|Y\|_F^2)+s,\qquad s=\|Y^\dagger U\|^2 .
$$
Here $\langle f_i,g_j\rangle=-\langle U,y_j\rangle$ by orthogonality of the original columns. We have $s\le u\|Y\|_F^2$ and $s\le cu/(c+u)$. For the latter choose a unit B superposition maximizing the overlap with $U$. Its retained and detected squared norms are at least $s/u$ and $s/c$ respectively. Thus the total is at most $2c$ if $u\le c$, and otherwise at most
$$
 2c+(1-c/u)cu/(c+u)\le c(3-2c)\le1
$$
since $u\le1-c$, $c\le1/2$. Take $k=1$ in (8). Use $\rho=1$ with a unique active label and $\rho=1/2$ with both, as just proved. For all (1,2) records use the coincidence term alone by (3).

Suppose now $L<1/2$. By (5) and $C_{RR}=0$,
$$
 \sum_h\|p_i^R\|^2\le c\|Z_R\|^2+u\|C\|^2 . \tag{9}
$$
If there are no (1,2) records and only one active B label, (4) gives $\sum_h|E_{ij}|^2\le c+(u-c)\|y_j\|^2\le c\le1-u$. Use $k=\rho=1$.

In all remaining cases take $\rho=1/2$ and $k=(1-u)/(2c)\ge1/2$. The total coincidence sum over both labels is at most $2c$, which together with (9) fits the budget. If any (1,2) record exists, (3) implies $a^2=\|x^R\|^2\le L<1/2$ for the common dark A column. Otherwise both (1,1) labels occur and $b^2\le1/2$. In either event (8) gives the required charge for ranks (1,1). For each (1,2) record the same budget with both $q$ columns gives at least
$$
 4kP_h+\frac{\|B'\|_F^2}{\|Y\|_F^2+2}
 \ge P_h\left(\frac{2}{1-a^2}+\frac{1}{2a^2}\right)
 \ge 4P_h.
$$
Indeed $c=1-u-a^2$ and $k\ge1/(2(1-a^2))$. The minimum of the parenthesis is $9/2$. All global charges together are at most the squared norm one of the ancilla. This proves Theorem B.

## 6. Attainment and a boundary check

Let $h_0,h_1,k_0,k_1$ be four measured modes. Put $f=(h_0+h_1)/\sqrt2$, $c'=(h_0-h_1)/\sqrt2$ and similarly $g,d'$ on the $k$ modes. In order $A_0,A_1,B_0,B_1,C_0,C_1,D_0,D_1$ use the columns
$$
 R_0,\ f,\ T_0,\ g,\ c',\ R_1,\ (d'+T_1)/\sqrt2,\ (d'-T_1)/\sqrt2 .
$$
These columns are orthonormal. The normalized Bell ancilla becomes $(c'd'+c'T_1+R_1d'-R_1T_1)/2$. Each record $h_l k_m$ has diagonal amplitudes $((-1)^{l+m},(-1)^m,(-1)^l,-1)/4$ in data order $00,01,10,11$. There is no leakage. The signs are CZ up to local phases. The four probabilities sum to $1/4$.

Crossing cannot simply be dropped from the general problem. For example write $R=R_1,T=T_1$ temporarily. In the four retained and two measured modes $h,k$, take the following eight columns multiplied by $\epsilon=1/5$:
$$
 R_0,\ h+T,\ T_0,\ k+R,\ h+R-T,\ R,\ k+T-R,\ -2T .
$$
The squared Frobenius norm is $17/25<1$. Stack the positive square root of the remaining Gram matrix $I-V^\dagger V$ under this matrix $V$ and detect those extra rows in vacuum. The click $hk$ gives exactly $\epsilon^4\,{\rm CZ}/\sqrt2$ by multiplication, although both inputs cross. Erasing the $R$ in $k+R$ and the $-R$ in $k+T-R$ gives a one-way example covered by Theorem B. These examples separate hypotheses, without beating the known probability. Opposite-rank responses in the presence of crossing and simultaneous two-way transmission remain obstacles to a general upper bound.

A mixed-rank example for Theorem B uses the eight columns
$$
 R_0,\ R+2T_0+h,\ 2T_0+h,\ k,\ h-T_0,\ T_0+2R,\ k+T,\ -T
$$
scaled by $1/5$. The squared Frobenius norm after scaling is $23/25$. The ancilla before normalization and scaling is $(h-T_0)(k+T)-(T_0+2R)T$. Again the $hk$ coefficient is CZ. The B response is invertible, the same-block $TT$ sector is nonzero, and the direct transmission crosses from A to T. The [local checks](verify.py) exercise these examples.

## 7. Mixed ancillary states

The same bounds hold for any density operator supported on the two-photon subspace of the ancillary modes, with no initial correlation with the data. Require each accepted branch as a channel, including its leakage subspace, to be a nonnegative constant times the specified unitary channel. Decompose the state spectrally. On each branch the Choi matrix is a positive sum of the corresponding pure-state Choi matrices. Since the sum has rank at most one, each summand has range in the same line or is zero. Thus every pure component obeys the branch condition, with the same correctable gate and possibly a different scalar. The subset of rows in Theorem B depends only on the data columns. Apply the relevant bound to each component and average. Attainment in the full allowed class follows from the pure construction above.
