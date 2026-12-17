# Two signals, arbitrary hidden subgraphs and a linear bracket-length bound

Denis Titov · Independent researcher

## Theorem and proof structure

For every $n\ge2$ in [PC-90237](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90237), the two voltage gradients have Lie rank $2n+\binom n2-1$ off a proper algebraic subset of the positive orthant. In particular every smooth common first integral is locally a function of the squared norm there. Words of length at most $12n-18$ suffice for $n\ge3$, and three suffice for $n=2$. Length counts occurrences of generators including repetitions.

**Extension.** Retain the five direct edges on the two readouts and the two fixed inputs (there is no input-to-input edge). Join every hidden node to all four of these vertices and take **any simple graph** among hidden nodes, including the empty graph. For $k=n-2$ hidden nodes and $e_H$ retained hidden pairs put $m=5+4k+e_H$. The generic Lie rank is $m-1$ with the same length bound. Furthermore on the block of hidden-to-zero and retained hidden-pair conductances one may replace identity mobility by **any fixed symmetric positive definite matrix** $C$, keeping identity on the other edges with no cross-block mixing. For each such fixed choice the conserved quadratic form uses $C^{-1}$ on this block. Genericity is in the positive conductances.

**Scope relative to earlier work.** [Bo Chen, issue 2487](https://github.com/OpenRSI-Foundation/physics-commons/issues/2487) also obtains the original all-size statement by a different method. The quantitative and structural extensions are part of our claim. See [comparison and verification](review.md) for the distinction. We make no priority claim for the original yes/no answer.

We use the bracket $[U,V]=DV\,U-DU\,V$. Evaluation of all bracket words has the same span as evaluation of their smooth module. This follows from the product rule for the bracket. Thus invertible smooth recombinations are allowed on any open set on which they are nonsingular. We use the analytic equations near a boundary point to test rational minors. All retained conductances are independent variables. The physical domain is always the positive orthant.

The proof has two parts. Elimination leaves five effective edges. A finite polynomial calculation on a four-dimensional ellipsoid recovers the changing scale and the ten oriented areas of this five-coordinate description. Each area acts on hidden variables by a projected bracket of two response gradients. We prove full rank for those projected brackets in every hidden dimension, by analyzing their first two orders where the couplings to three terminals vanish. The area construction itself works with an arbitrary number of hidden variables.

## 1. Five edge coordinates

Number the readouts 1 and 2, and use 3 and 0 as labels for the high and low **terminals**, respectively. There are $k=n-2$ hidden nodes, indexed separately. The direct conductances are
$$
 t=(a_1,b_1,a_2,b_2,c_{12}).
$$
Write $y=(r_1,r_2,r_3,B)$ for the others. The $r_i\in\mathbb R^k$ are hidden-to-terminal links, regarding the two readout nodes temporarily as terminals. $B$ consists of the links to 0 and the hidden pair links, each counted once. Let $L(B)$ be the hidden grounded matrix, i.e. the diagonal of the links to 0 plus the weighted Laplacian of the hidden pair links. In the complete case the linear map $B\mapsto L(B)$ is an isomorphism onto real symmetric matrices, since off-diagonals give pair weights and row sums give ground links. For a subgraph, simply omit absent edges in the definition. The map stays injective and its range contains all diagonal matrices. Use the Euclidean metric in **edge variables**, without transferring it to a Frobenius metric on matrices.

For the extension with mobility, denote the physical block by $\beta$, write $\beta=C^{1/2}B$ and use $L(B)$ henceforth for the grounded matrix formed from $C^{1/2}B$. The velocity $\dot\beta=C\nabla_\beta x_i$ becomes $\dot B=\nabla_B x_i$. The new $L$ is still injective with the same range. The mass term $|B|^2/2$ in these coordinates is $\beta^T C^{-1}\beta/2$ physically. All the following calculations use these Euclidean coordinates, with $C=I$ in the original problem.

For $k>0$ put
$$
 G_r=(L(B)+\operatorname{diag}(r_1+r_2+r_3))^{-1},
 \quad R_{ij}=r_i^T G_r r_j\quad(1\le i<j\le3),
 \quad D_i=\mathbf1^T r_i-r_i^T G_r r_i\quad(i=1,2).
$$
The five added effective conductances in the order of $t$ are
$$
 R=(R_{13},D_1-R_{13}-R_{12},R_{23},D_2-R_{23}-R_{12},R_{12}).
 \tag{1}
$$
Indeed eliminating the hidden voltages subtracts $r_i^TG_r r_j$ in the readout block and adds $r_i^TG_r r_3$ on the right. A possible edge between the fixed terminals is immaterial. In particular both readouts depend only on $d=t+R(y)$.

For $d=(a,b,a',b',c)$ define
$$
 D=(a+b)(a'+b')+c(a+b+a'+b'),\quad
 x=a(a'+b')+c(a+a'),\quad z=a'(a+b)+c(a+a').
$$
The two voltages are $x/D,z/D$. An equivalent generating pair in the direct-edge variables is
$$
 f_1(d)=(D-x,-x,0,0,z-x),\qquad
 f_2(d)=(0,0,D-z,-z,x-z). \tag{2}
$$
To see this, take any readout covector, multiply it by the inverse of the symmetric two-node reduced matrix to get the free adjoint $q\in\mathbb R^2$, and differentiate the nodal equation. The differential has coefficient vector $(q_1 f_1+q_2 f_2)/D$. Thus the replacement is invertible when $D\ne0$. Each $f_i$ is homogeneous quadratic and $d^T f_i(d)=0$.

Let $Z=(DR)^T$, a matrix with five columns. By the chain rule a field corresponding to $f$ has components
$$
 \dot t=f,\qquad \dot y=Z f,\qquad \dot d=K f,\qquad
 K=I+Z^T Z,\quad P=(I+ZZ^T)^{-1},\quad B_*=Z K^{-1}.
 \tag{3}
$$
The mass $M=(|t|^2+|y|^2)/2$ is constant since $Z^Ty=R$ by homogeneity. We use the following ten fields on the hidden variables, for $i<j$ in the five-coordinate ordering:
$$
 V_{ij}=P[Z_i,Z_j],\qquad Z_i=\nabla_y R_i. \tag{4}
$$
They are tangent to $M_0(y)=(|y|^2+|R(y)|^2)/2$. Indeed $\nabla M_0=(I+ZZ^T)y$, and $y^TDZ_i=0$ by homogeneity and Hessian symmetry. The factor $P$ is important in this assertion.

## 2. Hidden rank for every $k\ge1$

We claim the span of Lie words in (4) is $\ker dM_0$ at
$$
 y_0=(0,0,0,B_0),\qquad G=L(B_0)^{-1}=\operatorname{diag}(g_1,\ldots,g_k)
$$
with distinct positive $g_i$. The retained hidden pair weights here are physically zero, with physical hidden ground links $1/g_i$. The fields are smooth in a whole neighborhood. We may replace the five response functions in the brackets by $D_1,D_2,R_{12},R_{13},R_{23}$ through a constant invertible recombination of exterior pairs. In doing so $P$ is always computed in the **original** coordinates (1).

Use $r$ for all three columns together. At $y_0$ the $r$ blocks of $P$ are
$$
 P_1=P_2=J=(I+\mathbf1\mathbf1^T)^{-1},\qquad P_3=I.
$$
The $B$ block is $I$, with no mixing at this point. Near $r=0$ the off-diagonal blocks between $r$ and $B$ are $O(|r|^2)$, since every $B$ derivative of a response is quadratic or smaller in size. In the next computations we take $B=B_0$. For a possible normal covector $\lambda$ in $B$ coordinates define
$$
 L_\lambda=L(\lambda),\qquad Q=G L_\lambda G.
$$

### 2.1. Values and first derivatives

Denote $P[\nabla F,\nabla H]$ by $V(F,H)$. At $r=0$, $V(D_i,R_{ij})$ with $i=1,2$ and $j\ne i$ has only one nonzero block, $P_jG\mathbf1$ in column $j$. Use $R_{ji}=R_{ij}$ throughout. For three distinct column indices $i,j,l$, put
$$
 U=V(R_{ij},R_{il}).
$$
This field vanishes at $r=0$ for every $B$. Its linear part in $r$ and the quadratic term in its $B$ component are
$$
 (DU\,r)_j=-P_jG^2 r_l,\qquad (DU\,r)_l=P_lG^2 r_j,\qquad
 \lambda^T U_B=r_j^T(QG-GQ)r_l+O(|r|^3).
 \tag{5}
$$
The unspecified first derivative blocks vanish. For $i\in\{1,2\}$ and distinct $i,j,l$ the field $T=V(D_i,R_{jl})$ also vanishes there for every $B$, with
$$
 (DT\,r)_j=-P_jG^2 r_l,\qquad (DT\,r)_l=-P_lG^2 r_j,\qquad
 \lambda^T T_B=r_j^T(GQ+QG)r_l+O(|r|^3).
 \tag{6}
$$

Here is the calculation. The first $r$ derivatives of $R_{ij}$ start with $G r_j,G r_i$ in the two indicated slots, and its $B$ derivative paired with $\lambda$ is exactly $-r_i^TG_r L_\lambda G_r r_j$. The translation part of $\nabla D_i$ is $\mathbf1$ in slot $i$, and its linear correction there is $-2Gr_i$. In (5) the two linear swaps give the skew pair of blocks. Differentiating the $B$ derivatives in these same directions gives $-r_j^TGQ r_l+r_j^T QG r_l$. In (6) the linear parts have disjoint columns. The translation in slot $i$ differentiates $G_r$ to $-G^2$ at zero, and differentiates $G_r L_\lambda G_r$ to $-GQ-QG$. Derivatives of the quadratic term $r_i^T Q r_i$ from $D_i$ against the disjoint linear swap give zero. Other terms are of higher order. Multiplication by $P$ changes the linear blocks as displayed and leaves the quadratic $B$ expressions unchanged because the unprojected brackets vanish at zero and the mixing is $O(|r|^2)$.

### 2.2. Filling the three columns

Bracketing with a vanishing field applies its derivative to an available value, up to sign. For the pair of columns 1 and 2 in (5) we can therefore obtain the powers of $JG^2$ on $JG\mathbf1$ in each column separately. This vector is cyclic. Indeed $JG^2$ is self-adjoint in the $J^{-1}$ metric. For an eigenvector $u$ with eigenvalue $\xi>0$,
$$
 (g_i^2-\xi)u_i=\xi\sum_t u_t .
$$
The sum cannot vanish by distinctness of $g_i^2$, so no denominator is zero and each eigenspace is one-dimensional. Summation gives $\sum_i(g_i^2-\xi)^{-1}=1/\xi$. Then
$$
 \sum_i \frac{g_i}{g_i^2-\xi}
 =\frac1{\sqrt\xi}+\sum_i\frac1{g_i+\sqrt\xi}>0 .
$$
Thus $u^TG\mathbf1\ne0$. The spectral decomposition and a Vandermonde matrix prove cyclicity, including $k=1$. These are pure $r$ directions. We detail the length count in the generators (4). Write $T_0=JG^2$ and $w_0=JG\mathbf1$. In each of the first two columns we have $T_0^s w_0$, $0\le s<k$, at length at most $s+1$ by starting in the appropriate one of those columns and alternating. In the third column the initial vector is $G\mathbf1$. The rotation (5) between the first and third columns supplies $G^2 T_0^{s-1}w_0$ for $1\le s<k$ at length at most $s+1$. Applying $J$ to this **list of values** gives exactly the same cyclic basis as before. Thus all pure $r$ directions are available using length at most $k$. This count also covers $k=1$ without a rotation.

### 2.3. Ruling out missing hidden directions

Let a covector annihilate the values at $y_0$ of all words of length at most $2k+1$ in (4). By the preceding step it is $(0,\lambda)$. Call it $\eta$. We do not assume constant rank nearby or the existence of a first integral with derivative $\eta$.

For every pure $r$ vector $v$ choose a constant combination $X_v$ of words of length at most $k$ with value $v$. On the fast column space define
$$
 H(v,w)=-\eta(DX_v\,w).
$$
This is well defined since the difference of two choices has zero value and its derivative on $w$ is killed by $\eta$, by bracketing with $X_w$. The resulting length is at most $2k$. It is bilinear and symmetric by the same bracket identity. For $A=U$ or $T$ from (5)–(6), $A(y_0)=0$, $\eta DA=0$, and $DA\,v$ is pure $r$. Evaluation of $[X_v,[X_v,A]]$ gives
$$
 0=\eta(D^2 A[v,v])+2 H(v,DA\,v).
 \tag{7}
$$
The length is at most $2k+1$. In fact the other term before applying $\eta$ is $DA\,DX_v\,v$, which is killed. This avoids a regularity assumption on the distribution.

Let $H_j$ be the symmetric diagonal blocks of this bilinear form and set $E_j=H_j P_j G^2$. In (7) take only $r_j,r_l$ nonzero and extract the mixed coefficient by subtracting the two one-column tests. The off-diagonal blocks of $H$ contribute only pure terms. Equations (5) and (6) respectively give
$$
 E_j-E_l^T=QG-GQ,\qquad E_j+E_l^T=GQ+QG .
$$
Both tests exist for the pairs $(1,3)$ and $(2,3)$. It follows that $E_j=QG$ for all three $j$. In particular $H_3=QG^{-1}$ is symmetric, so $Q$ commutes with $G$ and is diagonal. Also $H_1=H_3 J^{-1}=H_3(I+\mathbf1\mathbf1^T)$ is symmetric. A diagonal matrix satisfying this condition is scalar. Consequently $Q=cG$, $L_\lambda=cG^{-1}$ and $\lambda=cB_0$. This is precisely the unavoidable normal $dM_0$ at $y_0$. The hidden rank claim follows.

## 3. A fixed angular calculation

For a positive definite $5\times5$ matrix $K$ as in (3) and $v^TKv=1$, use the two tangent fields $F=f_i(Kv)$, $i=1,2$. For now keep $y$, and hence $K$, fixed. Add ten scalar coordinates $A_{ij}$ and one scalar $s$ with rates
$$
 \dot v=F,\qquad
 \dot A_{ij}=v_i F_j-v_j F_i\quad(i<j),\qquad
 \dot s=-\langle Z v,DZ[ZF]v\rangle .
 \tag{8}
$$
The notation $DZ[q]$ means the derivative of the five-column matrix in direction $q$. Added coordinates do not enter the right sides.

At $y_0$, let $p=k+1$. Then $K=\operatorname{diag}(1,p,1,p,1)$. For $v=(a,b,d',e,c)$, put $u=F_2$, $w=F_4$ where subscripts here denote **components** of a chosen $F$. By (1), $Z v$ has columns $b\mathbf1,e\mathbf1,0$ and zero $B$ part. The $s$ rate in (8) is $-\mathbf1^TG\mathbf1$ times
$$
 -2b^2u-2e^2w+(c-b-e)(e u+b w).
 \tag{9}
$$
This follows by differentiating the quadratic terms of $\sum v_i R_i$ on those two columns. This nonzero constant rescaling of the extra coordinate does not affect rank.

**Finite lemma.** For every real $p\ge1$, the two lifts with angular fields $f_i(Kv)$, areas as in (8) and last rate (9) have rank 15 at the positive ray through $v_*=(1,2,3,5,4)$. More precisely the rank assertion is on each ellipsoid through a point of that ray with the scale of $v_*$ chosen accordingly.

Here is an integer certificate. Label the two fields by 0 and 1 and take right nested brackets, e.g. $001=[0,[0,1]]$. Use the following rows, in order,
$$
 0,\ 1,\ 01,\ 001,\ 101,\ 0001,\ 0101,\ 1101,\ 00001,\ 00101,\
 01101,\ 10001,\ 10101,\ 11101,\ 000001 .
$$
At $v_*$ keep the first four angular components, the ten areas in lexicographic pair order and (9). The determinant $D_*(p)$ has degree at most 116. Each generator is of degree at most two in $p$ and derivatives are only in $v$, giving the bound twice the sum of word lengths. Write $\Delta_f$ for forward difference in $p$. The certificate is
$$
 \Delta_f^j D_*(1)>0\quad(0\le j\le87),\qquad
 \Delta_f^j D_*(1)=0\quad(88\le j\le116).
 \tag{10}
$$
The differences suffice at positive integers, which are all that the network needs. The code also converts to ordinary powers of $p-1$ by adding $\Delta_f^j D_*(1)/j!$ times the polynomial $\prod_{i=0}^{j-1}(p-1-i)$. The ordinary coefficients too are positive from degree 0 through 87 and zero thereafter through 116. This verifies the real version of the finite lemma.

For clarity the finite arithmetic in [angular.py](angular.py) is specified here. For each $p=1,\ldots,117$, compute $J_{\emptyset}(v_i)=(v_*)_i$ and $J_w$ as the ordered product of directional derivations indexed by the word $w$. For any polynomial product $ab$ use
$$
 J_w(ab)=\sum_{S\subseteq\{1,\ldots,|w|\}}J_{w_S}(a)J_{w_{S^c}}(b)
$$
preserving order, with repeated terms counted separately. For a coordinate $z$, $J_{wi}(z)$ is $J_w$ of the rate of $z$ in field $i$. Thus only five coordinates need recursion. Expand a bracket by prefixing a letter on the left minus appending it on the right, recursively. This gives the matrix just described with no numerical differentiation. Take fraction-free determinants, then replace each list by successive differences, reading its first element at each stage. By Newton interpolation, at positive integer $p$ the determinant is the sum of these coefficients times $\binom{p-1}{j}$, with positive constant term. A word of length $l$ has degrees $l+1,l+2,l+3$ in $v$ in its angular, area and last parts. Rescaling $v_*$ to the ellipsoid therefore just rescales rows and columns. The ambient fields preserve $v^TKv$, so their brackets restricted to the ellipsoid are the intrinsic brackets. The fifth angular component is dispensable since $(Kv_*)_5\ne0$.

## 4. Lifting the calculation to the actual Lie algebra

Assume $k\ge1$. Use variables
$$
 \rho=(d^TK^{-1}d)^{1/2},\qquad v=K^{-1}d/\rho,\qquad d=\rho K v .
$$
Work locally above $y_0$ and the unit-ellipsoid direction of $v_*$. At $\rho>0$ sufficiently small, the two effective generators may be scaled so $\dot t=\rho F$, where $F=f_i(Kv)$. Indeed (2) is quadratic and $D(Kv)>0$ here. The $y$-component is $\rho ZF$. Differentiating $\rho^2$ and using $d^T F=0$ gives the **exact** radial equation
$$
 \dot\rho=-\rho^2\langle Z v,DZ[ZF]v\rangle .
 \tag{11}
$$
The first four $v$ rates are the first four components of $F+O(\rho)$ since $\dot d=\rho K F$. The fifth coordinate of $v$ can be solved analytically from $v^TKv=1$ in this chart.

To remove the first-order displacement in $y$, put
$$
 y'=y-B_* d,\qquad T_y(u,v)=DB_*[Z u]K v .
$$
Equation (3) gives $\dot y'=-\rho^2 T_y(F,v)$. Using $B_*=ZK^{-1}$ gives
$$
 T_y(u,v)=P\,DZ[Zu]v-B_*(DZ[Zu])^T Z v.
$$
The second term is symmetric in $u,v$ componentwise by symmetry of the Hessians of $R_i$. Therefore
$$
 T_y(u,v)-T_y(v,u)=\sum_{i<j}(u_i v_j-u_j v_i)V_{ij}.
$$
Use the final coordinate $w=y'+\rho^2 T_y(v,v)/2$. Since $\dot y=O(\rho)$ and $\dot\rho=O(\rho^2)$,
$$
 \dot w=\frac{\rho^2}2\sum_{i<j}(v_i F_j-v_j F_i)V_{ij}(y)+O(\rho^3). \tag{12}
$$
All remainders in the chart are analytic with the indicated factors. In particular $w=y+O(\rho)$, with identity derivative in $y$ at $\rho=0$. We can use coordinates $(v_1,\ldots,v_4,\rho,w)$ without fixing the mass.

For any **fixed finite** word the leading four angular components and the leading coefficient of $\dot\rho/\rho^2$ are the corresponding bracket components of (8) with the parameter frozen at $y=w$. The leading coefficient of $\dot w/\rho^2$ is the same linear combination of the ten area components with multipliers $V_{ij}(w)/2$. Indeed an angular derivative acts at order zero, a $w$ derivative is multiplied by $O(\rho^2)$, and applying an $O(\rho^2)\partial_\rho$ term to $\rho^2$ times an analytic function produces $O(\rho^3)$. This proves the assertion by induction including all error terms needed for each bracket. No estimate uniform in bracket length is used.

Use the fifteen words from Section 3. Form a square table with four **actual** angular entries, one **actual** radial entry divided by $\rho^2$, and ten **auxiliary** area entries from (8) frozen at $y$ with the actual $v$. The area entries serve only as coefficients in (12), not as physical coordinates. This table extends analytically to zero and is invertible near the chosen base point by (9)–(10). Take the ten row combinations that give zero in the first five positions and twice a unit vector in the area positions. Divide the resulting actual vector fields by $\rho^2$. For $\rho>0$ these fields belong to the physical Lie module. Their angular and radial components vanish exactly and their $w$ components extend analytically as
$$
 V_{ij}(w)+O(\rho).
$$
Thus their brackets in the limit have precisely the brackets of (4) as $w$ components, since they differentiate only $w$. By Section 2 those through hidden word length $2k+1$ give $\dim y-1$ independent directions for small positive $\rho$. Every lifted generator uses original words through length six. Bracketing smooth combinations of words through lengths $a,b$ gives a smooth combination through length $a+b$, since terms from differentiating coefficients use shorter words. Thus the physical length required is at most $6(2k+1)=12n-18$. No bound on the number of terms or control switches is implied. Five more combinations project onto the four angular and one radial coordinates, using the same invertible table. This gives $\dim y+4=\dim(t,y)-1$ independent directions. The mass bound excludes any more.

## 5. Returning to the positive network

For $k=0$ there are only the two-node fields (2). At $v_*$ the first four words of the finite lemma, with $p=1$ and the first four angular columns only, give determinant $-776728092$. Thus the rank is four there.

For $k>0$ take $y=y_0$, $v$ the specified unit-ellipsoid direction and $\rho>0$ small. Then $R=0$, so $t=\rho Kv$ has all entries positive. The physical hidden ground links are positive and the remaining hidden links are zero. This curve in the new chart approaches the tested point since $w=y_0+O(\rho)$. We have therefore tested the rational gradients at a regular boundary point. Indeed the hidden grounded matrix is invertible near $B_0$, and $D(d)=\rho^2 D(Kv)\ne0$. At a fixed small positive $\rho$ the changes of coordinates and feedback were invertible on a neighborhood. By the module product rule some collection of actual words of the stated length in the original fields has a nonzero minor there. By continuity it remains nonzero with all present links positive. In the extension we can pass back to physical variables by the fixed invertible linear map. These words are rational in the original conductances, as is the minor. Its numerator is a nonzero polynomial. On the positive orthant the grounded matrix is positive definite, so the original gradients and their brackets are defined throughout. The numerator cannot vanish on an open subset. This proves the asserted generic rank for every size. The argument applies separately for every permitted choice of the retained physical links and of the mobility.

A smooth common first integral is annihilated by all words. At a regular point it therefore has zero derivative tangent to every nearby mass sphere. Local sphere coordinates give the stated dependence on $M$. Conversely $M$ is conserved. The standard orbit theorem for smooth fields also gives an open reachable neighborhood within the sphere, using finite compositions of flows and their inverses in the positive domain. The individual positive and negative unit controls are allowed. The conclusion supplies no bound on steering time, and no control statement at all symmetric points.
