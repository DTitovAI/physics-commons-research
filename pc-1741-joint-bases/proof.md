# Qutrit projective measurements from three spherical coverings

Denis Titov · Independent researcher · PC-1741

## 1. Statement

For the [measurement menu problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1741), a menu consists of at most $m$ fixed orthonormal bases of $\mathbb C^d$. Given a target basis of rank-one effects $P=(P_i)_{i=1}^d$, one may draw a menu basis and apply a classical stochastic map to its outcome. Both choices may depend on the target. The draw is shared by all labels. Write $\eta_d(m)$ for the best universal visibility, so the output effects must equal $\eta P_i+(1-\eta)I/d$ simultaneously. Write $M_d(\eta)$ for the least sufficient budget. The feasible sets are closed by compactness of the basis spaces and the probability simplices, with a closed condition for each target, and feasibility extends downwards by uniform random output.

**Finite result.** For $\eta_* = 900064790147/10^{12}$,
$$
 489\ \le\ M_3(\eta_*)\ \le\ 40834,\qquad
 488\ \le\ M_3(0.9)\ \le\ 40834 .
$$
The upper bound uses a specified menu, with at most 19 basis and deterministic output-map pairs needed in the mixture for any one target. The lower bounds hold even with arbitrary stochastic output maps.

For comparison, the explicit upper estimate in [our earlier proof, §1, (1)](https://github.com/DTitovAI/physics-commons-research/blob/071d9fddabba1146be9427287d87fb153756c3ae/pc-1741-basis-menus/proof.md) first guarantees $>0.9$ at $N=11$, hence $[4N(N+1)]^3=147197952$ bases. The old loss bound is $9\pi^2/(8N^2)$. These are sufficient budgets, with no assertion of optimality.

**Asymptotic result.** With $L_m=m^{1/3}(1-\eta_3(m))$,
$$
 2^{-1/3}\ \le\ \liminf L_m\ \le\ \limsup L_m\
 \le\ \frac{15}{4}\left(\frac25\right)^{1/3}\frac{2\pi}{3\sqrt{3}} < 3.342 .
$$
This bracket is independent of the earlier existence argument for the limit. The [dimension-uniform estimates](uniform.md) also apply when $d$ grows. The exact optimal finite menus and the exact numerical asymptotic constant are left open here.

## 2. Two sphere coverings give qutrit rays

Let $V_1,V_2,V_3$ be finite subsets of the unit sphere in $\mathbb R^3$, of sizes $n_1,n_2,n_3$. Their convex hulls contain the concentric balls of radii $b_1,b_2,b_3\in[0,1]$. Require $V_3=-V_3$. Put
$$
 e_l=(1-b_l)/2,\quad
 t=\max\{(1-e_2)e_1,e_2\},\quad
 \alpha=1-3t,\quad \beta=b_3 .
$$
Suppose $t\le1/3$. In any fixed two-dimensional frame use the correspondence
$$
 R(x,y,z)=\tfrac12\begin{pmatrix}1+z&x-iy\\x+iy&1-z\end{pmatrix}.
$$
On the sphere this is a rank-one projector. The ball condition implies that the corresponding qubit projectors simulate, by convex combinations, $(1-e_l)R+e_l(I_2-R)$ for every qubit ray $R$. In particular at least one listed ray has overlap at least $1-e_l$ with $R$.

Fix a coordinate vector $u$ in $\mathbb C^3$. Use $V_1$ in $u^\perp$ to obtain $n_1$ unit rays $v$. In each plane with frame $(u,v)$ place the qubit projectors from $V_2$, first sending one chosen sphere point to the north pole by a fixed orthogonal transformation. The north pole always gives $uu^*$. This constructs a list $\mathcal Q$ of at most $1+n_1(n_2-1)$ projectors, called pivots.

**Ray assertion.** For every qutrit ray $P$,
$$
 \alpha P+tI\in\operatorname{conv}\mathcal Q. \tag{1}
$$

To prove this, test the hull by any Hermitian $H$. Set $D=\lambda_{\max}(H)I-H\succeq0$ and take a unit $x\in\ker D$. Choose a listed $v$ of overlap at least $1-e_1$ with the direction of the component of $x$ in $u^\perp$, arbitrary if this component vanishes. For the projection $A$ onto the plane $(u,v)$ we have $a=1-\|Ax\|^2\le e_1$. Let $y=Ax/\|Ax\|$ and choose a unit $z$ perpendicular to $y$ in the same plane. Then $z\perp x$ and
$$
 y=\sqrt{1-a}\,x+\sqrt a\,w
$$
with $w,z$ orthonormal in $x^\perp$. For $a=0$ complete the pair arbitrarily. The second covering gives a mixture $(1-e_2)yy^*+e_2zz^*$ in the pivot hull. Its cost against $D$ is
$$
 (1-e_2)a\,w^*Dw+e_2 z^*Dz\le t\operatorname{tr}D .
$$
Thus the support of the hull against $H$ is at least $\lambda_{\max}(H)-t\operatorname{tr}D=\alpha\lambda_{\max}(H)+t\operatorname{tr}H$, the maximum over all target matrices in (1). Separation proves (1). The mixture for a given $P$ can be obtained by linear feasibility on the pivot list. The maximizing direction $x$ used in the proof can depend on $H$.

## 3. One draw for the whole basis

For every pivot $Q$ fix a frame in $S=I-Q$ (we also use $S$ for its range). Each antipodal pair of $V_3$ gives a projective basis of $S$. Adjoin $Q$ as the third effect. The total budget is at most
$$
 m_0=(1+n_1(n_2-1))\,n_3/2 .
$$
All frames can be chosen before the target is known. For definiteness take the first coordinate vector for $u$, and use the remaining coordinates in order. For each ray use its normalized first nonzero column and obtain complement frames by orthonormalizing the projected coordinate vectors in order, dropping dependencies.

For any Hermitian contraction $Y$ on $S$, a binary measurement with effect difference $\beta Y$ is available on $S$. Indeed write $Y=cI_2+h\cdot\sigma$ in Pauli coordinates, where $|c|+\|h\|\le1$. Use total weight $\|h\|$ on signed axes representing the vector $\beta h/\|h\|$ in the hull of $V_3$ (omit when zero). Give weight $\beta|c|$ to the constant sign of $c$ and split the remaining weight equally between the constant signs. The latter choices can ignore the complement outcome of any fixed axis. They retain the pivot outcome.

Choose $i$ uniformly from the three labels and draw $Q$ with $\mathbb E[Q\mid i]=\alpha P_i+tI$ by (1). Write $j,k$ for the other two labels in cyclic order and $X=P_j-P_k$. Define
$$
 Y=X-QX-XQ+\operatorname{tr}(QX)I . \tag{2}
$$
Since $QXQ=\operatorname{tr}(QX)Q$, $Y$ annihilates $Q$. With $L=SXS$ we have $Y=L-\operatorname{tr}(L)S$, using $\operatorname{tr}X=0$. On the binary complement it has eigenvalues $-\lambda_2(L),-\lambda_1(L)$, with $\lambda_1,\lambda_2$ taken on that complement. Both are in $[-1,1]$. Subtracting the **entire** trace in (2) makes this contraction affine in $Q$.

Send the pivot to label $i$ and use the binary protocol for $Y$ to get the other effects $(S+\beta Y)/2$ and $(S-\beta Y)/2$ for $j,k$. The pivot and the binary axis and rule can all be drawn **before** measuring. Exactly one complete menu basis is used. Orthogonality of the targets now gives
$$
 \mathbb E[Y\mid i]=(1-2t)(P_j-P_k).
$$
For any fixed output $l$, put $A_l=\alpha P_l+tI$. Summing the three contributions, using $\sum_l A_l=I$, gives
$$
 \frac13\left(A_l+\frac{I+A_l}{2}
       +\frac{\beta(1-2t)}2(3P_l-I)\right)
 = \eta P_l+(1-\eta)I/3,\qquad
 \eta=\frac{1-3t+\beta(1-2t)}2 . \tag{3}
$$
This proves simultaneous simulation with the same mixture. A triple of Hermitian $3$ by $3$ effects summing to $I$ has at most 18 real affine coordinates. Carathéodory's theorem reduces the mixture to at most 19 deterministic tuples. Constructively, discard zero weights and repeatedly move along an affine dependence to eliminate one positive weight until at most 19 remain. Different targets may need different subsets. This does not give a universal menu of size 19.

## 4. Exact finite data

Read the three arrays in [nets.json](nets.json) in order. For each integer pair $(p,q)$ set $h=10^6$ and use the unit vector
$$
 (2ph,2qh,h^2-p^2-q^2)/(h^2+p^2+q^2).
$$
Only for the third array adjoin all antipodes. For the second array, after checking radii, send the first vector to the north pole by reflection normal to its difference with the pole (identity if equal). This preserves the entire sphere guarantee.

[check.py](check.py) verifies the following lower bounds by integers and fractions.

| Set | Vertices | Supporting triples | Certified radius |
|---|---:|---:|---:|
| First sphere | 49 | 94 | 0.947532 |
| Second sphere | 50 | 96 | 0.948714 |
| Binary sphere | 34 | 64 | 0.924471 |

Every facet has a noncollinear triple of vertices. For every triple with all other vertices on one side, the test places the origin strictly on the inner side and compares the squared distance to the plane with the squared claimed radius. The code also checks distinct unit points, noncollinearity and full dimension. These halfspaces contain the claimed ball, including in the presence of nonsimplicial facets.

Thus $t=0.025643$, $\alpha=0.923071$ and (3) yields exactly $\eta_*$. There are at most $1+49\cdot49=2402$ pivots and 17 axes per pivot, giving 40834 bases. The guarantee holds for every complex target basis. The [optional reconstruction](demo.py) samples particular targets only.

A simple infinite family can also be used without data files. For integer $k\ge3$ take both poles and $k-1$ rings at colatitudes $j\pi/k$, with $2k$ equally spaced common longitudes. This set is antipodal. Rounding the two angles makes each error at most $\pi/(2k)$. The scalar product with the rounded point is at least $2\cos(\pi/(2k))-1$ by the spherical cosine formula. Hence each $e_l$ is at most $\pi^2/(8k^2)$ with the same set on all three spheres. Formula (3) gives loss at most $7\pi^2/(16k^2)$ for a budget at most $(2+2k(k-1))^3/2$.

## 5. A necessary budget in dimension three

For an arbitrary dimension $d$, score a tuple $E$ on a basis $P$ by $\sum_i\operatorname{tr}(P_i E_i)$. For visibility $1-\delta$ this score is $d-(d-1)\delta$. Any attainable score is an average of scores of deterministic label maps applied to individual bases. Thus for every target some basis $B$ and function $f$ obey
$$
 \sum_j (1-\operatorname{tr}(B_j P_{f(j)}))\le(d-1)\delta. \tag{4}
$$
Each group with a common output contributes at most one to the score, since the group of orthogonal input effects sums to a subprojection.

Take $d=3$ and $0<\delta<1/2$. Equation (4) requires a permutation, since the score exceeds two. Fix a menu basis and a permutation. For a Haar-distributed target the relative unitary $U$ is Haar after applying the permutation. Success requires the sum of squares of all off-diagonal moduli of $U$ to be at most $2\delta$. Condition on the first column. Let $r=1-|U_{11}|^2$. Its density is $2r$ on $[0,1]$, by the uniform law on the simplex of squared moduli of a complex random unit vector (normalize independent complex Gaussians). The first row and column together use $2r$ of that budget.

The lower right two-by-two block has conditional law $H W$, where $W$ is Haar on $U(2)$ and $H$ is the positive square root of $I_2-vv^*$ for $v=(U_{21},U_{31})^T$. Indeed, completing the first column by any orthonormal frame and multiplying that frame on the right by a Haar unitary gives the conditional law. The lower block of the fixed frame has left Gram matrix $I_2-vv^*$, and its unitary factor is absorbed in $W$. Its squared Frobenius norm is $2-r$.

Put $Z=\operatorname{diag}(1,-1)$. In this block, the squared diagonal mass minus the squared off-diagonal mass is
$$
 G=\operatorname{tr}(H Z H W Z W^*).
$$
Diagonalize $H Z H$. Since the first column of $W$ is uniform and its first squared modulus is uniform on $[0,1]$, $G$ is uniform on $[-g,g]$ for eigenvalue gap $g$ of $H Z H$. We have $g\le2-r$, for example by writing $H Z H$ as a difference of two positive rank-at-most-one terms whose traces sum to $2-r$. Success requires $r\le\delta$ and $G\ge 2-4\delta+3r>0$. Its conditional probability is therefore at most
$$
 \frac12\left(1-\frac{2-4\delta+3r}{2-r}\right)
 =\frac{\delta-r}{1-r/2}
$$
on that interval, also valid when the true probability is zero.

For each permutation the probability is bounded by
$$
 \int_0^\delta 2r\frac{\delta-r}{1-r/2}\,dr
 \le \frac{\delta^3}{3}\left(1+\frac{\delta}{4-2\delta}\right).
$$
Here $1/(1-r/2)\le1+r/(2-\delta)$. The union of $6m$ success sets must cover the full measure, so
$$
 M_3(1-\delta)\ge
 \left[2\delta^3\left(1+\frac{\delta}{4-2\delta}\right)\right]^{-1}. \tag{5}
$$
At $\delta=1/10$ the right side is $19000/39$, and at $1-\eta_*$ it exceeds 488. The claimed integer bounds follow. As the loss goes to zero by §4, (5) gives the stated lower limit for $L_m$. No finite menu gives unit visibility, also by applying (5) to arbitrarily small positive losses.

## 6. A numerical upper endpoint for the asymptotic scale

We give the covering argument to specify the normalization. With a budget of $n$ sphere points one can ensure
$$
 e=(1-b)/2\le \frac{K+o(1)}{n},
 \qquad K=\frac{2\pi}{3\sqrt{3}},
$$
even requiring antipodal symmetry. Indeed, a covering with chord radius $R$ has $b\ge1-R^2/2$ by taking scalar products in every direction.

Fix a small angular diameter $\theta<\pi/4$. Partition the sphere into finitely many patches with piecewise smooth boundary of diameter at most $\theta$, in antipodal pairs, for instance by refining latitude and longitude sectors on a hemisphere and reflecting. For one patch in each pair, project orthogonally to a plane normal to a unit vector in the patch. In coordinates in that plane the inverse lift is $p\mapsto(p,\sqrt{1-|p|^2})$ in a suitable frame. It is Lipschitz with constant $\sec(2\theta)$ on the disk of radius $\sin(2\theta)$.

Use a planar triangular lattice with hexagonal Voronoi cells of circumradius $\rho=R\cos(2\theta)$ and area $3\sqrt{3}\rho^2/2$. Keep all centers of cells touching the projected patch. For small $R$ these centers lie in the larger disk because the patch projects into the disk of radius $\sin\theta$. Lifting gives chord distance at most $R$. Reflect the lifted points for the other patch. Each union of retained cells lies in a $2\rho$ neighborhood of the projected patch. Its area is at most the projected area plus $O_\theta(\rho)$ by finite boundary length. Projection does not increase area. Summing gives a sufficient point count
$$
 \frac{8\pi}{3\sqrt{3}\,R^2\cos^2(2\theta)}+O_\theta(R^{-1}).
$$
For fixed $\theta$ take $R^2$ equal to the displayed leading coefficient of $R^{-2}$ times $(1+\epsilon)/n$ and then let $n$ grow. Letting $\epsilon,\theta$ decrease proves the assertion. Unused budget and odd $n$ cause no restriction.

Use budgets $n,n,\lfloor4n/5\rfloor$. In (3) the loss is
$$
 1-\eta=\tfrac52t+e_3-2t e_3\le (15K/4+o(1))/n .
$$
The menu uses at most $(2/5)n^3$ bases. Taking $n=\lfloor(5m/2)^{1/3}\rfloor$ proves the upper endpoint for all sufficiently large budgets.

For comparison with the notation of (2) in the earlier proof, **if** one uses the earlier characterization $\lim L_m=(\pi^3\nu_3/12)^{1/3}$, these estimates bound its covering parameter by
$$
 6/\pi^3\le \nu_3\le 25/\sqrt{3}.
$$
None of the results above requires this identification.
