# A variance identity for disjoint edges in unrooted random forests

Denis Titov · Independent researcher

## Theorem

Give every forest of a finite graph mass equal to the product of its edge activities, including mass one for the empty forest. Omit zero-weight edges. Fix two positive edges $e=12$ and $f=34$ with four distinct endpoints. Suppose the remaining edges split into pieces with disjoint interiors, meeting only at the four terminals. Each piece is allowed to be

* an arbitrary graph meeting at most three terminals, or
* the union of **any** graph on the left, with terminals $1,2,h$, and **any** graph on the right, with terminals $3,4,h$, sharing just one interior vertex $h$.

The graph may also have arbitrary direct edges among the four terminals. Each piece may use its own separating vertex. Equivalently, examine each connected component after removing the four terminals, putting its incident edges back. For every component touching all four, it suffices that some single interior vertex separates its left attachments from its right attachments within that piece.

Then the two edge indicators have nonpositive covariance. It is **strictly negative exactly when a simple cycle contains both edges**. We give an identity for the magnitude. An example beyond an independent exterior is any number of pairs of complete graphs joined at private vertices $h_i$, with $1,2$ in each left clique and $3,4$ in each right clique. Their sizes, internal topologies and edge activities are unrestricted. Repeated terminal edges may be treated as parallel edges.

**A necessary configuration for a positive example.** In particular, positive correlation would require a cycle through the marks with the following property. After removing the two marked edges from the cycle, the two resulting paths must both have internal vertices and their interiors must be connected to each other off the four terminals. To see this, take any connected exterior component touching all four and restore its incident edges only. Apply the set version of Menger's theorem between the two left and two right terminals. If there are no two vertex-disjoint cross paths, one vertex separates the two sets. No terminal does so, since after removing a terminal the connected interior still touches both sides. Splitting the component at the separating vertex gives a piece of the prescribed form. Otherwise the two disjoint cross paths give exactly the stated cycle. A component touching fewer terminals already fits. The condition is necessary only.

The proof uses the three-terminal stability method of Scott Schubr and four-terminal elimination as in Bo Chen's submission #782. The additional step is to turn arbitrary separated pieces into squared distances and identify the entire Rayleigh difference with three nonnegative moments. See [scope and references](sources.md).

## The three-terminal input

Let the partition weights at $1,2,h$ be divided by the weight of keeping all three apart. Write them in the order all apart, $12$, $1h$, $2h$, all together as $1,A,x,y,t$. Set

$$
L=x+y,\qquad g=t-AL-xy,\qquad c=t-AL.
$$

We will only need

$$
L>0\quad\Longrightarrow\quad
u=\frac{c}{L(1+L)}\ \le\ p(1-p),\qquad p=x/L. \tag{1}
$$

The inequality is strict for $xy>0$. Here is a derivation included to make the use of earlier stability results checkable.

For any graph, the optional-mark polynomial is the sum of the forest weights multiplied by $\prod_C(1+\sum_{i\in C}z_i)$ over the tree components $C$ of each forest. It is real stable, meaning nonzero when all variables are in the open upper half-plane. To see this, start with $\det(\mathcal L+\operatorname{diag}(z))$, where $\mathcal L$ is the weighted Laplacian. It is stable by the positive imaginary part of the quadratic form. Its rooted forest expansion has a factor $\sum_{i\in C}z_i$ for each tree. This expansion also follows from Cauchy–Binet on incidence columns and unit vertex columns. A full minor has absolute determinant one exactly for a forest with one chosen root per component and vanishes otherwise, as seen by leaf elimination.

Apply the commuting operators

$$
\prod_i(1+\partial_i)\ \prod_{ij}(1-w_{ij}\partial_i\partial_j).
$$

In the rooted expansion a vertex derivative chooses a root and removes its variable. An edge derivative takes two distinct rooted trees with the specified roots and joins them by the selected edge with a minus sign. No tree supplies two roots. In a resulting tree the unmarked choices therefore contribute its vertex count minus its edge count, which is one. This gives exactly the optional-mark polynomial.

For completeness, the first operators are translations on multiaffine polynomials. For the second, freeze the other variables in the open upper half-plane and write the bivariate slice as $a+bz+cw+dzw$. For $d=0$ nothing changes. Otherwise $\operatorname{Im}(c/d)\ge0$ by the limit of the root in $z$ as $w$ tends to $+i\infty$. For fixed upper-half-plane $z$, the change $a\mapsto a-w_{ij}d$ shifts the root in $w$ by $w_{ij}/(z+c/d)$, of nonpositive imaginary part. This proves preservation. Real specialization follows by taking limits (Hurwitz's theorem, allowing the zero polynomial).

Specialize to the three terminals. Put $Z=1+A+L+t$. Dividing by the same all-apart weight as above gives

$$
 Z(1+z_1+z_2+z_h)+(1+L)z_1z_2+
 (1+A+y)z_1z_h+(1+A+x)z_2z_h+z_1z_2z_h.
$$

For real $z_h=s$ the bivariate Rayleigh difference is nonnegative, since stability of a real bivariate slice implies $bc-ad\ge0$ by the linear-fractional root formula. Thus

$$
 (A+A^2-g)s^2+2AZs+Z(A+AL+xy+g)\ge0.
$$

Its discriminant gives $g^2+(AL+xy)g\le Axy$. For $xy>0$ this forces $Lg<xy$ since $Lg\ge xy$ would give $g>0$ and a strict contradiction. If $xy=0$ then $g\le0$. This proves (1). In fact if $x=0$, every path from 1 to $h$ passes through 2 or there is no path. Factoring the graph at 2 therefore gives $t=Ay$ and $c=0$. The other endpoint case is identical. When $L=0$ we have $t=0$.

## Compressing a piece

Use the partition algebra on the terminals. Multiply two partitions by joining them if the ranks add, returning zero otherwise. Rank is the number of terminals minus the number of blocks. The unit keeps all terminals separate. The rule is associative because a rank deficit cannot be repaired by more joins. This is precisely the multiplication for gluing forests along terminals. A redundant connection creates a cycle, and interior components missing the terminals are already included in the coefficients. The linear functional $S$ sums the coordinates.

Write $E_{ij}$ for a single pair, $T_{ijk}$ for a triple, $J$ for the full join. Put $E=E_{12}, F=E_{34}$. These commute and square to zero. We may take out factors $1+aE$ and $1+bF$, even with real scalar $a,b$, since these just translate the two marked-edge variables. For a product $P$ the Rayleigh difference

$$
 \Delta(P)=S(EP)S(FP)-S(P)S(EFP)
$$

is invariant under those translations by multiaffinity. A scalar factor multiplies the difference by its square.

In a separated piece let the two normalized sides have the data of (1), with $(y_3,y_4,R,d,q,v)$ on the right corresponding to $(x,y,L,c,p,u)$ on the left. In particular $R=y_3+y_4$ and $q=y_3/R$. Strip the two side pair factors $1+AE$ and its right analogue. On the left this changes the $12$ mass to zero and the triple to $c$. Gluing at $h$ and then forgetting $h$ gives the following weights before further normalization.

| Partition | Weight |
|---|---:|
| All apart | $D=1+L+R$ |
| $12$, $34$ respectively | $c,d$ |
| $ij$ across the two sides | $x_i y_j$ with $x_1=x,x_2=y$ |
| $12j$, $i34$ respectively | $c y_j,x_i d$ |
| Full | $cd$ |
| Two pairs | $0$ |

Divide by $D$ and strip $1+cE/(1+L)$ and $1+dF/(1+R)$, i.e. multiply by their inverses with the minus signs. For $LR>0$ the resulting element is
$$
 1+m B,\quad m=LR/D,\qquad
 B=\sum_{i,j}p_i q_j E_{ij}
 -u(E-\sum_j q_j T_{12j})-v(F-\sum_i p_i T_{i34})-uv(EF-J), \tag{2}
$$

where the two probability vectors are $(p,1-p)$ and $(q,1-q)$. For example, the new coefficient of $E$ is $-cR/[D(1+L)]$, and that of $EF$ is $-cd/[D(1+L)(1+R)]$. If $LR=0$ the element is one and is dropped.

For an arbitrary piece on $1,2,3$, use $3$ in place of $h$ in the three-terminal calculation alone. Strip $1+AE$ and $1+cE/(1+L)$. This gives (2) with $m=L$, $q=1$, $v=0$. Relabel for the other triples. A direct cross edge gives point masses on its endpoints and $u=v=0$, with $m$ its activity. A single-side piece contributes only a scalar and a translation. Write $H>0$ for the product of all removed scalar weights, including the original all-apart weights and the $D$ factors where applicable.

## Distance calculation

Index the retained pieces by $i$. For $i\ne j$ put

$$
 a_{ij}=p_i+p_j-2p_i p_j-u_i-u_j,\quad
 b_{ij}=q_i+q_j-2q_i q_j-v_i-v_j.
$$

Here $p_i$ denotes the scalar left probability of piece $i$, changing the index convention from (2). Set both diagonals to zero. By (1) these are squared distances of points

$$
 X_i=(p_i,\sqrt{p_i(1-p_i)-u_i}\,e_i),\quad
 Y_i=(q_i,\sqrt{q_i(1-q_i)-v_i}\,e_i),
$$

using orthonormal $e_i$. Each square root occupies a coordinate private to that piece.

Let $M=\sum m_i$, $D_0=1+M$, $P=\prod(1+m_i B_i)$. Define $L_2,R_2,W$ by summing $m_i m_j$ times $a_{ij}, b_{ij}, a_{ij}b_{ij}$ respectively over unordered distinct pairs. For each unordered triple let $a,b$ be the three pair values in matching order and put

$$
 T=\sum_{i<j<k}m_i m_j m_k
 \left[\tfrac12(\sum a)(\sum b)-a\cdot b\right].
$$

The multiplication rule gives

$$
 S(EFP)=D_0,\quad S(EP)=D_0+R_2,\quad S(FP)=D_0+L_2,\quad
 S(P)=D_0+L_2+R_2-W+T. \tag{3}
$$

Here are details of the cancellations. A single $B_i$ contributes one to each functional. For two indices let $a^0,b^0$ be the row and column disagreement probabilities before subtracting the $u,v$ terms. With $E$ inserted, the two cross edges need distinct columns, and only the two $-vF$ corrections survive, giving $b_{ij}$. The row formula is symmetric. Without an insertion the cross-cross term is $a^0+b^0-a^0 b^0$. Terms linear in one side correction contribute $-(u_i+u_j)(1-b^0)-(v_i+v_j)(1-a^0)$. The two opposite side products and the two $EF-J$ corrections give $-(u_i+u_j)(v_i+v_j)$. This sums to $a_{ij}+b_{ij}-a_{ij}b_{ij}$.

At three indices only rank-one terms of each factor enter. Draw row and column labels independently using each piece's probabilities. For three cross edges to span a tree there must be a unique exceptional row label and a unique exceptional column label at different indices. Let $P_i,Q_i$ denote the respective probabilities that $i$ is exceptional. The unsimplified value is $\sum_{i\ne j}P_i Q_j$. A term $-u_i E$ subtracts $u_i$ times the probability of distinct columns at the other two positions. The $-v_i F$ terms work the same way, and one of each adds $u_i v_j$ for $i\ne j$. Thus the value is $\sum_{i\ne j}(P_i-u_i)(Q_j-v_j)$. Since $a_{ij}=(P_i-u_i)+(P_j-u_j)$ and likewise for $b$, this is the stated triple expression. Higher products vanish by rank.

The [interpolation check](algebra.py) encodes a partition by any spanning forest for its blocks and tests for cycles on multiplication. For each factor, both sides of every product identity for (3) are separately affine in the pair $(p,u)$ and in the pair $(q,v)$. In particular each triple summand uses at most one left and one right disagreement. Testing $(0,0),(1,0),(0,1)$ in each pair therefore suffices identically. This check uses formal parameters, which need not be realizable by a physical piece.

## The identity and its equality cases

Suppose $M>0$. Select index $i$ with probability $m_i/M$, take the corresponding point pair, and subtract the two respective means to obtain random vectors $X,Y$. Define

$$
 V_X=\mathbb E\|X\|^2,\quad V_Y=\mathbb E\|Y\|^2,\quad
 K=\mathbb E(\|X\|^2\|Y\|^2),\qquad
 C=\|\mathbb E[XY^{\mathsf T}]\|_F^2 .
$$

Then $L_2=M^2V_X$, $R_2=M^2V_Y$. With independent index samples $i,j,k$ the distance products have expectations

$$
 \mathbb E[a_{ij}b_{ij}]=2K+2V_XV_Y+4C,\qquad
 \mathbb E[a_{ij}b_{ik}]=K+3V_XV_Y .
$$

These follow by expanding centered squared distances, or by conditioning on $i$ for the second identity. The triple expression vanishes on repeated indices because the distances are then $(0,a,a)$ and $(0,b,b)$ up to permutation. Its mean is three times the second expectation minus $3/2$ times the first. Consequently

$$
 W=M^2(K+V_XV_Y+2C),\qquad T=M^3(V_XV_Y-C).
$$

Writing $Z$ for the original forest sum with the two marked activities, (3) now yields

$$
 \boxed{
 \frac{-Z^2\operatorname{Cov}(\mathbf1_e,\mathbf1_f)}{w_e w_f H^2}
 =L_2R_2+(1+M)(W-T)
 =M^2\left[V_XV_Y+(1+M)\{K+(2+M)C\}\right].
 }
$$

The first equality uses the multiaffine derivative formula for covariance. If $M=0$ the middle expression is zero directly. In particular, for $M>0$ there is a lower bound $H^2 M^2 V_XV_Y$ on the original Rayleigh difference, and equality to **zero** is equivalent to at least one point cloud being constant.

For the cycle characterization, the left support of one piece consists of the possible starting terminals of a path to the separating vertex avoiding the other left terminal. These correspond exactly to the positive $x,y$ weights, by selecting a path alone. The right statement is identical. In a three-terminal piece one side is a singleton and the shared terminal on that side acts as the separating vertex. Every supported left choice combines with every supported right choice. By strictness in (1) two distinct pieces have positive left distance exactly when they allow different left choices, and similarly on the right. If both variances are positive there are two pieces differing in both point coordinates. Indeed start with a pair differing on the left. If they agree on the right, compare them to a third point differing on the right. The resulting two disjoint cross paths make the required cycle with $e,f$. Conversely a simple cycle uses two disjoint cross paths. Their interiors avoid all four terminals and they must use distinct pieces since a single piece cannot support two disjoint cross paths. Thus both variances are positive.

This proves the stated theorem for the specified pair. A four-terminal component with two internally disjoint cross paths can fall outside this construction. No sign assertion is made for all graphs.
