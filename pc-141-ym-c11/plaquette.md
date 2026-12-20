# A four-link transfer inequality and a 32-link score bound for the SU(3) plaquette

**Partial result for [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11).** This is a working proof. The full target is an interval of width at most 0.001.

## 1. Claim and conventions

On the four-dimensional periodic hypercube of integer side $L\ge5$ use independent Haar probability measures, one per positive link. The density is proportional to $\exp(2S)$ with $S=\sum_p X_p$ and $X_p=\operatorname{ReTr}U_p$. Each unoriented elementary plaquette occurs once. This is the defining representation of $SU(3)$ and $\beta_W=6$. Put $X+iY=\operatorname{Tr}U_p$, $x=X/3$, $y=Y/3$, $u=E x$, $v=E x^2$. Isometries of the cube, Haar invariance under inversion and the real part in $S$ give the same $u,v$ on each face.

The claim is
$$
  \boxed{0.431 < u \le 0.691}.
$$
All decimals specifying inequalities and witnesses are exact rationals. The closed interval therefore contains the plaquette expectation for every periodic subsequential limit, even if the side lengths are all odd. No uniqueness, clustering or continuum passage enters. There is no reflection-positivity block to extrapolate from even tori. The only transfer positivity needed below is proved in §4. The width 0.260 leaves the requested precision open.

## 2. Differentiation along a transported frame

Use an orthonormal basis $H_a$ of traceless anti-Hermitian matrices for $-\operatorname{Tr}(H_aH_b)=\delta_{ab}$. Then $\sum_a H_a^2=-(8/3)I$. An oriented edge can be taken in either direction, changing its variable by inversion if needed. Fix a base corner, and for each selected oriented edge $e$ take a path with product $A_e$ from the base to its tail. In a common order each path uses only unselected edges and strictly earlier selected edges. Let $D_e^a$ differentiate along
$$
 U_e\mapsto A_e^{-1}\exp(t H_a) A_e U_e,\qquad
 V_e=(D_e^a S)_a .
$$
This vector field has zero Haar divergence since its coefficient does not depend on its own variable. For $i$ preceding $j$,
$$
 E[V_i\cdot V_j]=-\tfrac12 E\sum_a D_j^a D_i^a S .
 \tag{1}
$$
The derivative in $j$ does not hit the frame for $i$. Formula (1) holds for the diagonal as well. Each diagonal equals $24u$ since a link has six incident plaquettes and the one-link Laplacian gives $-(8/3)X_p$ on each. Distinct edges with no common plaquette give zero.

For two edges in order along a directed path around the same face, with frames transported along that path, the common face contributes $4u$. Indeed, both variations insert the same generator at the beginning of the path after cyclically moving the starting point of the trace. The mixed derivative summed over $a$ is $-(8/3)X_p$. If the edges instead start along two paths with the same origin and destination whose quotient bounds the face, with transport along each respective path, their contribution is $-4u$. The two factors then act on a product $AB^{-1}$ by left multiplication and inverse right multiplication. This reverses the mixed sign. These statements concern the common face only. For unrelated frames the absolute contribution of a common face is at most 4. Each mixed trace then consists of two generator insertions, possibly with a minus sign, separated by unitary products. Hilbert–Schmidt Cauchy–Schwarz bounds each by 1, and (1) supplies a factor $1/2$ on eight terms.

Take the four edges of the chosen face in cyclic order with frames along their prefixes. Write $V_0$ for their average. Each pair contributes $4u$, so $E|V_0|^2=(4\cdot24+12\cdot4)u/16=9u$. For a smooth real function $h$ of the face holonomy, each derivative inserts $H_a$ at the same base. Thus
$$
 2E[V_0\cdot\nabla h]=-E\Delta h.
 \tag{2}
$$
Any selected edge outside the face has zero expected pairing with $\nabla h$, by Haar integration by parts in that edge. If $V$ is $V_0$ plus a constant linear combination of these extra forces and $E|V|^2\le\gamma u$, expanding $E|\nabla h+cV|^2\ge0$ gives, for $c>0$,
$$
 E[\|\nabla h\|^2/c-\Delta h+c\gamma x]\ \ge\ 0.
 \tag{3}
$$

## 3. Neighbouring edges

Take the square in the first two coordinates. The following choices specify all frames.

* For each side oriented from its tail to its head, consider the three-step detour in the same plane around the adjacent square exterior to the chosen face. Orient these edges along the detour. Their paths start with the prefix up to the tail of the original side and continue along the detour up to the edge. Sum these 12 forces as $D$.
* Translate the four oriented sides by each of $+e_3,-e_3,+e_4,-e_4$. For each translated edge, go along the original prefix then take the one transverse step to its translated tail. Sum these 16 forces as $F$. The transverse connectors themselves are unselected.

Order the original sides first, then the four detours in their path orders, then the translated edges. In particular none of the transported mixed derivatives in (1) differentiates the earlier frame. Each extra edge is opposite in circulation to its associated original side, contributing $-4u$ to that pair. It shares no other face with an original side. Each detour contains three unordered aligned pairs, each contributing $4u$. There are four unordered pairs across adjacent detours at corners. The translated edges give six pairs in each of their four planes. Use the absolute bound 4 on the corner and translated pairs. All other off-diagonal terms vanish. The incidence check is independent of $L\ge5$ because the selected coordinates span at most three lattice steps. See [geometry.py](geometry.py).

Consequently
$$
 E[V_0\cdot D]=-12u,\quad E[V_0\cdot F]=-16u,\quad
 E[D\cdot F]=0,\quad
 E|D|^2\le384u+32,\quad E|F|^2\le384u+192 .
$$
For $u\ge0.68$ take $A=0.028$, $B=0.024$, $V=V_0+AD+BF$. Then
$$
 E|V|^2/u \le 9-24A-32B+(384+32/0.68)A^2+(384+192/0.68)B^2 < 8.29.
$$
For smaller $u$ the desired upper bound is automatic. The variance test below uses only $V_0$ and $\gamma=9$, independently of this split.


## 4. A temporal insertion and a spatial nontrivial-sector constraint

Choose the fourth direction as time. On a spatial slice let $K$ be the tensor product of Haar convolutions with $k(g)=e^{2X(g)}$. Let $W$ multiply by the product of spatial weights and $P_g$ be the orthogonal projection that averages independent site gauge transformations on the slice. Simultaneous gauge transformations of the two slices preserve the convolution kernel because $k$ is central. Hence $P_g$ commutes with $K$ and $W$. The transfer operator is
$$
 T=W^{1/2}P_g K W^{1/2}.
$$
In the periodic trace, the site averages integrate the timelike links, and the two halves of each spatial weight combine. This gives the stated partition function without a gauge-volume constant. The same construction works with one temporal weight replaced by any continuous central insertion times its weight. For normalized Haar convolution the eigenvalue on an irreducible sector $R$ is the character coefficient divided by its dimension.

Write $\chi=\operatorname{Tr}$, so $k=\exp(\chi+\bar\chi)$. If $m_{Rj}$ counts copies of $R$ in $(3\oplus\bar3)^{\otimes j}$, put
$$
 a_R=\sum_{j\ge0}\frac{m_{Rj}}{j!},\qquad
 d_R=\frac{\sum_{j\ge0}j m_{Rj}/j!}{6a_R}.
$$
These are the coefficient for $k$ and the ratio of coefficients for $xk$ and $k$, respectively. The nonnegative series converge absolutely also after weighting by dimensions, by evaluation at identity. In particular $K$ and $T$ are positive semidefinite trace class and $T^{L-1}$ is positive semidefinite, with no parity condition. All $a_R$ are positive. Tensoring highest weight $(p,q)$ by $3\oplus\bar3$ gives increments $(1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)$ omitting negative coordinates. Thus $j\ge p+q$. For $p+q\ge4$ we have $d_R\ge4/6$. For the other ten sectors, truncating at 50 and bounding the remaining denominator by $6^{51}/(51!(1-6/52))$ in addition to its partial sum gives
$$
 d_R\ge d+\delta\,\mathbf 1_{R\ne0},
 \qquad d=0.42253,\qquad\delta=0.15355.
 \tag{4}
$$
Here 0 denotes the trivial sector. The numerator only needs its lower sum. The implementation is in [characters.py](characters.py) and [verify.py](verify.py).

Set $H=W^{1/2}T^{L-1}W^{1/2}$, $Z=\operatorname{Tr}(HK)$ and $\rho=K^{1/2}HK^{1/2}/Z$. The range of $H$ is gauge invariant, so the remaining gauge projection can be dropped in the trace with gauge-invariant insertions. For a given spatial link the probabilities of irreducible sectors in $\rho$ are nonnegative and sum to 1. A temporal face based on that link has mean $u$ equal to the weighted sum of $d_R$ by the insertion just proved. Write $s$ for its nontrivial probability, the same on every link by symmetry. Then
$$
 u\ge d+\delta s .
 \tag{5}
$$
This argument uses ratios only inside convergent traces of the original convolutions.

Now let $O$ multiply by $x$ on a spatial plaquette and use Hilbert–Schmidt vectors
$$
 J=H^{1/2}K^{1/2}/\sqrt Z,\qquad C=H^{1/2} O K^{1/2}/\sqrt Z .
$$
We have $\|J\|^2=1$, $\langle J,C\rangle=u$, and $\|C\|^2=E[x_t x_{t+1}]\le v$. The latter two equalities insert the observable on one slice or on consecutive slices. Let $P$ be the joint projector onto the trivial representation on all four edges of this spatial face. Let $z$ and $r$ be the probabilities under $\rho$ of at least one and of all four edges being nontrivial, respectively. Since these projectors commute with one another, $z+3r\le4s$ by counting.

There is a useful constraint on $w=\|CP\|^2$. On just the four edges $P$ projects onto the constant unit vector and $OPO$ is the rank-one operator on the vector $O1$. Squaring the Haar norm gives $1/18$ by character orthogonality. On each of the four edges this vector belongs to the sum of fundamental and antifundamental sectors. Their common one-link eigenvalue relative to the constant eigenvalue is $a_{10}/(3a_0)=d_0$ by conjugation symmetry. Tensoring with the untouched positive convolution on all other links gives the operator inequality
$$
 O K P O \ \le \frac{1}{18d_0^4} K P_{\rm all\ nontrivial},
 \qquad w\le M r,\qquad M=1.745.
$$
The comparison holds on the full slice before taking the trace against $H$. It uses $d_0\ge d$ from (4).

Apply twice the scalar-product bound $2\operatorname{Re}\langle j,c'\rangle\le a\|j\|^2+\|c'\|^2/a$ with coefficients $a=0.303$ on the right projection $P$ and $b=1.92$ on its complement. Since $M<3ab$,
$$
 \begin{aligned}
 2u&\le a(1-z)+bz+w/a+(v-w)/b\\
   &\le a+4(b-a)s+v/b\\
   &\le a+4(b-a)(u-d)/\delta+v/b .
 \end{aligned}
 \tag{6}
$$

## 5. Two rational polynomial witnesses

For each row of the table below the polynomial
$$
 P=c\,[R(x)-c\gamma x+\Delta h]-\|\nabla h\|^2
 \tag{7}
$$
is strictly positive on the trace domain. The expected value of $R$ is consequently nonnegative by (3). Write $10^6 h=h_0(x)+y^2 h_2(x)$.

| Purpose | $R(x)$ | $\gamma$ | $10^6 c$ | $h_0$ | $h_2$ |
|---|---|---:|---:|---|---|
| Upper, if $u\ge0.68$ | $0.691-x$ | 8.29 | 50467 | $-431958x+120422x^2-27866x^3$ | $-19854+10187x$ |
| Second moment, all $u$ | $0.38+0.586(x-0.432)-x^2$ | 9 | 36875 | $-35909x-205972x^2+71458x^3$ | $-24289+15498x$ |

The first row gives the upper endpoint. Use $v\le 0.38+0.586(u-0.432)$ from the second row in (6). The left hand side minus the resulting right hand side is affine decreasing in $u$ and strictly positive at $0.431$. Thus $u>0.431$.

For replication, writing $G_{ij}=\langle\nabla i,\nabla j\rangle$ in unnormalized variables gives
$$
 G_{XX}=3/2+X-X^2/2+Y^2/6,\quad
 G_{YY}=3/2-X+X^2/6-Y^2/2,\quad
 G_{XY}=-Y-2XY/3 .
$$
Indeed on a diagonal matrix differentiate its eigenangles with the orthogonal projection onto the traceless plane, then use $\operatorname{Tr}(U^2)=(X+iY)^2-2(X-iY)$. Class invariance extends this to all matrices. Contract $G$ against the first derivatives for the gradient square, and against the Hessian with drift $-(8/3)(Xh_X+Yh_Y)$ for the Laplacian. Only even powers of $Y$ survive (7).

Eigenangles $\theta,\phi,-\theta-\phi$ give $X=2mn+2m^2-1,\ Y^2=4(1-m^2)(n-m)^2$ for $m=\cos((\theta+\phi)/2)$, $n=\cos((\theta-\phi)/2)$. Simultaneous sign reversal permits $m\in[0,1]$, $n\in[-1,1]$. [enclosure.py](enclosure.py) substitutes $m=a', n=2b'-1$ on the unit square. For degree $d'$ the monomial $t^i$ has Bernstein coefficient $\binom{k}{i}/\binom{d'}{i}$ at $k\ge i$, zero below. Use the tensor product in two coordinates. Subdivision at midpoints by de Casteljau uses integer addition and positive rescalings after clearing denominators. Strict positivity of all coefficients implies positivity on the entire closed box, since the basis is a nonnegative partition of unity.

Both polynomials have bidegree $(12,6)$. The upper witness has 3, 2 and 8 positive final boxes at depths 1, 2 and 3. The second-moment witness has 14 and 8 at depths 2 and 3. In both cases the boxes cover the square. The small numerical convex programs were used only to find coefficients. To check the exact inequalities run **python3 -B verify.py** from this directory with assertions enabled. See [output](checks.txt). A separate one-face calculation included in the script gives $u\le0.7133$ without the neighbouring edges. Replacing $0.691$ by $0.690$ with the same ring witness fails the pointwise test. This checks the witness, not optimality of the endpoint.


## 6. A limitation that can be checked without Monte Carlo

Consider only the reduced data used after taking scalar bounds. Retain a single-face probability law, (3) for every smooth $h$ and every $c>0$ with $\gamma=8.29$ and 9, the one-link character identities for temporal insertions, and the scalar inequalities on $s,z,r,w$ in §4, including
$$
 u\le \sqrt{(1-z)w}+\sqrt{z(v-w)} .
$$
This relaxation discards the simultaneous realization of all link and face data on one lattice.

For each $\tau=3,4$ take the one-face density $e^{\tau X}/a_0(\tau)$ with $a_R(t)$ the character coefficients of $e^{t X}$. Integration by parts gives $E\|\nabla X\|^2=8u/\tau$. Completing the square in (3) with $V=(\tau/2)\nabla X$ works since $E|V|^2=2\tau u\le8.29u$. The one-link mixture weights
$$
 \pi_R=\frac{a_R(2)a_{\bar R}(\tau-2)}{a_0(\tau)}
$$
are nonnegative and normalized by orthogonality. They reproduce the one-link insertion identities by character expansion against $e^{(\tau-2)X}$, including the identity for $x$. Take the four labels independently, $s=1-\pi_0$, $z=1-(1-s)^4$, $r=s^4$ and use the scalar slack $w=0$. Direct estimates in [verify.py](verify.py) give $u^2<zv$ in both cases. The same estimates give $0.580<u<0.581$ and $0.677<u<0.678$, respectively. They bound the omitted Haar integrals by the absolute tail of $e^{3\tau}$ since $|x|\le1$.

Thus this reduced system alone has width greater than 0.096, even with arbitrary polynomial degrees in (3). These are witnesses for the relaxation only. They make no assertion of multiple physical phases or realizable transfer states. A next test would retain simultaneous two-face insertions and transport their shared-link representation through both loops, instead of only using the union count $z+3r\le4s$.

## 7. Scope and comparison

[The project](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11) asks for a certified interval at this coupling for all periodic limits. The numerical bootstrap of [Guo, Li, Yang and Zhu](https://arxiv.org/abs/2502.14421) gives context. Our argument uses elementary transfer positivity and integration by parts, with no numerical feasibility assumption. M. Drake Stapleton reports $[0.358989,0.826523]$ at $\beta_W=6$ in [an infinite-volume calculation](https://zenodo.org/records/24879616), and $[0.15199607,0.73776715]$ in [Milestone 8](https://zenodo.org/records/25222278) covering sufficiently large even tori. These are comparisons with the author's reported values, without certifying those calculations or claiming an exhaustive priority search. The new interval is strictly inside both quoted intervals. No comparison to an unverified or inaccessible narrower certificate is asserted.

