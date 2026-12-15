# Negative edge correlation across arbitrarily many linked pairs of paths

Denis Titov · Independent researcher

## Statement

Give each acyclic edge set of a finite graph weight equal to the product of its edge activities. Normalize over all forests, including the empty one. Delete zero-weight edges and ignore loops. Mark positive edges $e=12$ and $f=34$ with distinct endpoints. The rest may be a union of any number of pieces with disjoint interiors meeting only at the four terminals. Allow any mixture of

1. arbitrary graphs on at most three of the terminals with any interior,
2. an arbitrary graph on terminals $1,2,h$ glued to an arbitrary graph on $3,4,h$ at a private interior vertex $h$,
3. **any tree joining the four terminals**, with every tree edge optionally replaced by its own arbitrary two-terminal network.

Every individual activity is free. The covariance of the two occupancies is nonpositive, strictly negative exactly when a simple cycle contains both marks.

The new case is a tree that supports vertex-disjoint cross paths internally linked off the terminals. For example, take $1-u-3$ and $2-v-4$ with an additional $uv$ link. Take any number of copies, also allowing $3,4$ interchanged on any subset. In [#1032](https://github.com/OpenRSI-Foundation/physics-commons/issues/1032), the single-separator condition excluded even one such piece from the theorem. Here a four-terminal test applies independently to each piece even in a mixture of the two orientations. Cycle rank and the number of attachments are unbounded across pieces.

The proof combines a general composition inequality with a finite exact polynomial certificate. The old case is included to explain why the composition works with all the previous pieces. A general four-terminal component can still fail to have any of these descriptions.

## 1. Four-terminal coordinates

Compress forests within each piece to the partition of the terminals induced by connectivity. Include missing terminals as singleton blocks. Sum their weights in each coordinate and divide by the positive all-apart weight. Write $P$ for the resulting vector. In the partition algebra two basis partitions multiply to their join if ranks add and to zero otherwise. Rank is four minus block count. This is the forest gluing rule, since connecting already connected vertices creates a cycle. The rule is associative since a rank loss cannot be recovered. Denote the unit by $1$, a pair by $E_{ij}$, the triple missing $i$ by $T_i$, the three two-pair partitions in order $12|34,13|24,14|23$ by $R_0,R_+,R_-$, and the full join by $U$. Let $S$ sum the coordinates.

Multiplication composes pieces. For the total normalized product $P$ put
$$
\Delta=S(E_{12}P)S(E_{34}P)-S(P)S(R_0P).
$$
If $Z$ is the unnormalized sum with marks and $H_0$ is the product of removed all-apart weights, the covariance is $-w_e w_f H_0^2\Delta/Z^2$ by differentiating the multiaffine sum. Multiplication by $1+rE_{12}$ or $1+rE_{34}$ for any real $r$ leaves $\Delta$ invariant by cancellation.

Use the additive coordinates of $\log P$, computed by $N-N^2/2+N^3/3$ for $N=P-1$. Positive ranks above three vanish. Ignore the coefficients of the two marked pairs by the preceding invariance. Arrange the four other pair coefficients in a matrix $Q$ with rows $1,2$ and columns $3,4$. These are nonnegative. Call the triple coefficients $t_i$, the two-pair coefficients $\ell_0,\ell_+,\ell_-$ and the full coefficient $k$. Set
$$
G_i=t_i+\tfrac12(\ell_++\ell_-),\quad
H=\ell_++\ell_--2\ell_0,\quad h=\ell_+-\ell_-,\quad
\kappa=k+\ell_0-\ell_+-\ell_-.
$$
Use $M=\sum Q_{ij}$, the four row and column totals $r_i$, and for $M>0$ put $x=r_1/M,\ y=r_3/M$. Use $I_1=I_3=1,\ I_2=I_4=0$. Define
$$
\begin{aligned}
V_x&=M x(1-x)-G_3-G_4,\qquad V_y=M y(1-y)-G_1-G_2,\\
C&=Q_{13}-Mxy,\\
B(s,t)&=\sum Q_{ij}(I_i-s)^2(I_j-t)^2
-G_1s^2-G_2(1-s)^2-G_3t^2-G_4(1-t)^2\\
&\quad+\tfrac12[H+h(2s-1)(2t-1)] .
\end{aligned}
$$

**Identity, valid for arbitrary pieces.**
$$
\Delta=V_x V_y+(1+M)\left[M B(x,y)+(2+M)C^2+2hC-\kappa\right]. \tag{1}
$$

To check, set the marked coefficients in the logarithm to zero, write $\delta=Q_{13}+Q_{24}-Q_{14}-Q_{23}$ and expand the exponential. Then $S(R_0P)=1+M$, $S(E_{12}P)=1+M+r_3r_4+G_1+G_2$ and similarly for the other insertion exchanging sides. For $S(P)$ use
$$
1+M+e_2(Q)+e_3(Q)+\sum_iG_i(1+r_i)+\kappa-(MH+\delta h)/2 ,
$$
where $e_k$ denotes the elementary symmetric function on the four entries. Indeed a triple accepts precisely the incident edges of its missing terminal, while a two-pair accepts the four edges crossing its two blocks. Substituting gives (1), using $MC=\det Q$ and $\delta=M(2x-1)(2y-1)+4C$. The check in [identity.py](identity.py) multiplies the partitions directly with fourteen free logarithm coordinates and clears $M^3$.

## 2. A sufficient test that survives parallel gluing

Index pieces by $i$ and compute the preceding quantities locally with mass $\mu_i$, centers $p_i,q_i$ and variances $V_{xi},V_{yi}$. Zero-mass pieces just factor into scalars and same-side edges, since no cross path is possible. Omit them. If none remain the covariance vanishes.

For every remaining piece it suffices that $V_{xi},V_{yi}\ge0$ and
$$
\frac{V_{xi}V_{yi}}{1+z}+z B_i(s,t) -\kappa_i-h_i^2/\mu_i\ \ge 0
\qquad (z\ge\mu_i,\quad 0\le s,t\le1). \tag{2}
$$
Indeed $V_x=\sum(V_{xi}+\mu_i(p_i-x)^2)$ with the companion formula on the right. Hence $V_x V_y\ge\sum V_{xi}V_{yi}$. The polynomial $B$ is additive at common arguments. Finally
$$
(2+M)C^2+2hC \ge -h^2/M\ge-\sum h_i^2/\mu_i
$$
by completing a square and weighted Cauchy–Schwarz. Apply (2) at $(z,s,t)=(M,x,y)$. One strict piece suffices for a strict sign. This test is a sufficient condition only.

## 3. Earlier pieces

The following input is the compression in [#1032, three-terminal input and compressing a piece](https://github.com/DTitovAI/physics-commons-research/blob/1f6efb0a2168e239a2faa13123a40216ba8a8339/problem-63-separators/proof.md). For clarity, in a left graph meeting $1,2,h$ write the normalized masses as $1,A,l_1,l_2,T$ in order apart, $12,1h,2h$, together. With $L=l_1+l_2>0$ set $p=l_1/L$, $u=(T-AL)/(L(1+L))$. The three-terminal inequality is $U_x=p(1-p)-u\ge0$. Indeed, for $g=T-AL-l_1l_2$ the optional-mark stability discriminant gives $g^2+(AL+l_1l_2)g\le A l_1l_2$ as proved in the linked argument, so $Lg\le l_1l_2$. Use $R,q,v,U_y$ for the other side.

Here are verification details for the inequality, following the optional-mark method credited in [sources.md](sources.md). For a general network, weighting each tree component $C$ additionally by $1+\sum_{j\in C}z_j$ gives a real stable polynomial. Indeed start with the determinant of the graph Laplacian plus the diagonal of the variables. Its imaginary part as a matrix is positive definite in the upper half-planes, and its determinant expands into rooted forests by Cauchy–Binet. In an incidence and vertex-column minor the nonzero choices are exactly a forest and one root per component, with determinant of modulus one by peeling leaves. Apply the commuting operators
$$
\prod_i(1+\partial_i)\prod_{ij}(1-w_{ij}\partial_i\partial_j).
$$
An edge derivative joins two trees by the selected edge with negative sign, using their roots. Every unmarked final tree consequently has multiplicity its vertex count minus its edge count, hence one. The first operators translate. In a bivariate slice $a+bz+cw+dzw$ with other variables in the upper half-plane, the second operator does nothing for $d=0$. Otherwise $\operatorname{Im}(c/d)\ge0$ by taking the limit of the $z$ root as $w$ goes to positive imaginary infinity. For fixed upper-half-plane $z$ the $w$ root moves by $w_{ij}/(z+c/d)$ with nonpositive imaginary part. This proves stability. Real specializations follow by limits.

Set nonterminal variables to zero, write $Z_3=1+A+L+T$ and put $z_h=r$ real. After normalization, the coefficients in order $1,z_1,z_2,z_1z_2$ are
$$
Z_3(1+r),\quad Z_3+(1+A+l_2)r,\quad Z_3+(1+A+l_1)r,\quad 1+L+r .
$$
By the linear fractional root formula, the product of the middle coefficients minus that of the outer coefficients must be nonnegative. Its coefficients in ascending powers of $r$ are $Z_3(A+AL+l_1l_2+g),2AZ_3,A+A^2-g$. The nonpositive discriminant yields the claimed inequality. In particular $Lg<l_1l_2$ if $l_1l_2>0$, since otherwise the positive $g^2$ term already forces a contradiction. Hence $U_x=0$ requires $p$ to be an endpoint of the unit interval.


After removal of marked-pair factors the piece has mass $\mu=LR/(1+L+R)$ in its cross entries. Its normalized element has constant one and the following coefficients, all to be multiplied by $\mu$.
* Cross entries are the outer product $(p,1-p)^\top(q,1-q)$. The two marked entries are $-u,-v$.
* The four triples in missing-terminal order are $v(1-p),vp,u(1-q),uq$.
* The three two-pairs are $-uv,0,0$, and the full join is $uv$.

For a triple on $1,2,3$, take $h=3$, $\mu=L,q=1,v=0$. Direct edges follow by concentrating both distributions. A zero side total leaves no cross mass. These rules follow by stripping the $12$ factor with activity $A$, gluing at $h$, dividing by $1+L+R$ and stripping the factor with activity $(T-AL)/(1+L)$, with the corresponding operations on the right. Taking logarithms gives
$$
\begin{aligned}
V_{xi}&=\mu(1+\mu)U_x,\quad V_{yi}=\mu(1+\mu)U_y,\quad h_i=0,\\
\kappa_i&=2\mu^2(1+\mu)U_xU_y,\\
B_i(s,t)&=\mu[(s-p)^2(t-q)^2+
(1+\mu)(U_x(t-q)^2+U_y(s-p)^2+U_xU_y)] .
\end{aligned}
$$
Thus the left of (2) is at least $\mu(1+\mu)U_xU_y(z-\mu)(1+z-\mu)/(1+z)$. These formulas too are tested symbolically.

## 4. The linked paths

An arbitrary two-terminal substitution is a scalar times a single edge, with activity the ratio of connected to disconnected forest masses. This follows from the same gluing rule. Prune dangling subtrees and suppress degree-two nonterminals by that substitution. A tree with a terminal acting as a branch point can be split at that terminal into pieces touching at most three terminals, unless all four terminals lie in a single remaining piece. Equivalently first split at every non-leaf terminal of the minimal connecting tree. With four terminal leaves we obtain a star or two trivalent vertices joined by an edge. The star and the split $12|34$ satisfy §3. The two remaining orientations are interchanged by swapping $3,4$.

Take spokes with activities $a,c$ on $1,3$ at one vertex, $b,d$ on $2,4$ at the other, and link activity $t$, all positive. Write
$$
A=1+a+c,\quad B_0=1+b+d,\quad D=AB_0+t(A+B_0-1),\quad W=abcd.
$$
Here $D$ is the all-apart weight. In this section set
$$
(r,s,u,v)=(ac(B_0+t),ad t,bc t,bd(A+t)),\quad m=r+s+u+v,\quad\mu=m/D.
$$
Thus $Q=(r,s;u,v)/D$ in row order. With bars denoting multiplication by $D^2$,
$$
\begin{aligned}
\bar G_1&=bcdt(1+c+t)+Wt/2,&\bar G_2&=acdt(1+d+t)+Wt/2,\\
\bar G_3&=abdt(1+a+t)+Wt/2,&\bar G_4&=abct(1+b+t)+Wt/2,\\
\bar H&=\bar h=-Wt, & K&=D^3\kappa=2Wt(A+t)(B_0+t).
\end{aligned}
$$
These follow by summing the 32 subsets before taking the logarithm. [identity.py](identity.py) checks these expressions directly, scaling each logarithm coordinate by $D$ to its rank, including an extra factor $D$ on the rank-two contribution to $K$.

Write $X=(r+s)(u+v)D-m(\bar G_3+\bar G_4)$ and $Y=(r+u)(s+v)D-m(\bar G_1+\bar G_2)$. The two local variances equal $X/(mD^2),Y/(mD^2)$. To bound the polynomial of §1, put $w=((1-\xi)(1-\eta),(1-\xi)\eta,\xi(1-\eta),\xi\eta)^\top$. Then $D^2 B_i(\xi,\eta)=w^\top S w$. The symmetric matrix has diagonal
$$
(ac A(B_0+t)^2,\ adt[ad+(a+d+1)(1+t)],\ bct[bc+(b+c+1)(1+t)],\ bdB_0(A+t)^2)
$$
and off-diagonal entries in order $12,13,14,23,24,34$
$$
(-acdt(B_0+t),-abct(B_0+t),0,-Wt,-abdt(A+t),-bcdt(A+t)).
$$
The integer check below proves $X,Y>0$ and positive definiteness of $S$. Since $\mathbf1^\top w=1$, Cauchy–Schwarz gives
$$
D^2 B_i(\xi,\eta)\ \ge\ L/Q_0,\quad
L=\frac{\det S}{WtD},\qquad Q_0=\frac{\mathbf1^\top\operatorname{adj}(S)\mathbf1}{WtD}.
$$
Here $Q_0$ is a scalar. Set $E=mK+\bar h^2$. Multiply the left of (2) after this lower bound by $(1+z)D^4m^2Q_0$. Writing $b_*=Dm(z-m/D)\ge0$, the result is
$$
F+J b_*+L b_*^2,\qquad
F=XYQ_0+(D+m)m^3L-(D+m)mEQ_0,\qquad
J=(D+2m)mL-EQ_0. \tag{3}
$$

## 5. Finite sign certificate

[certificate.py](certificate.py) proves strict positivity of (3) over the entire range by polynomial operations over the integers. First, the leading principal minors of $S$, and $X,Y,L,Q_0$ each have nonnegative coefficients and are nonzero. The two divisions by $WtD$ are checked by multiplying back.

Swapping the two hubs together with both pairs of their terminals and interchanging the left and right sides preserve the test. In the matrix these just permute the four coordinates of $w$ (the zero off-diagonal between the two within-hub paths is preserved). These symmetries allow the following three parametrizations, where $a,c,d,b$ on the right denote new variables.

* For opposite orders of the two pairs take the physical spokes $(a,a+b,c+d,d)$ with $a,d>0$, $b,c\ge0$.
* For the same order arrange the second minus first increment at least as large as the fourth minus third. Write the spokes $(a,a+d+e,c,c+d)$ with $a,c>0$, $d,e\ge0$. Put $U=c(c+1)$ and $T=d[(c+1)(1+d)+t(2c+d+1)]$. If $Ue\ge T$, use $e=(T+b)/U$. Otherwise use $e=Tb/[U(1+b)]$. Here $b\ge0$ and the latter range has $T>0$.

For a substitution of denominator $R$ (one in the first chart), form $f=R^{10}F$, $j=R^7J$, $\ell=R^4L$. The exponents are the checked degrees in the second physical spoke. The scaled polynomial is $f+j(R^3 b_*)+\ell(R^3 b_*)^2$. Let $N$ be the sum of the negative-coefficient monomials of $j$ with signs reversed. The code checks all coefficients of $f,\ell,4f\ell-N^2$ are nonnegative. Each remains positive when optional increments are set to zero and the other variables to one, so each is strictly positive everywhere required. As $j\ge-N$ this proves the result. The final three discriminant checks have 196,672, 943,431 and 2,311,091 nonzero terms. See [check output](certificate.txt). The subdivision was chosen by factoring the constant term at a missing spoke, which exposed a squared difference that changes sign at $Ue=T$ inside the same-order sector.

Consequently a single positive crossed tree gives strict negativity in any allowed mixture. It also supplies a common cycle by its two disjoint cross paths. When there is no such piece, the strictness characterization agrees with [#1032](https://github.com/OpenRSI-Foundation/physics-commons/issues/1032). To see this directly, any common simple cycle decomposes off the marks into two vertex-disjoint cross paths with no other terminal inside. They must belong to distinct positive-mass pieces since a triple or a separator excludes both paths in one piece. This implies $V_x,V_y>0$. Indeed if $V_x=0$, all $p_i$ coincide with a common endpoint by §2 and §3, whereas the two paths certify positive cross entries on different rows by selecting each path alone. The column argument is identical. Now if $\sum_i V_{xi}V_{yi}=0$ the inequality on the product of total variances is strict. Otherwise the lower bound in §3 for some piece is strict since $M>\mu_i$. Conversely, in the absence of any common cycle the marks are in distinct cycle blocks. The elementary block decomposition of a graph puts each simple cycle in one block, and every two edges of a nontrivial block lie on a cycle together (subdivide them and apply the two-vertex form of Menger's theorem). Thus the forest constraint and weights factor over the blocks and the marks are independent. Two-terminal substitutions preserve existence of the requisite paths, with a zero effective activity treated as deletion. This finishes the marked-pair theorem.

The graph in a positive example, if one exists, must escape this decomposition. No assertion is made that (2) holds for every possible graph.
