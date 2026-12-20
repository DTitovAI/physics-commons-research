# A finite algebraic characterization of each fixed-particle Coulomb Lieb–Oxford constant

## 1. Result

For fixed integer $N\ge2$, let $\rho$ range over nonnegative densities on $\mathbb R^3$ with mass $N$ and $J=\int\rho^{4/3}<\infty$. Write $H=\tfrac12\iint\rho(x)\rho(y)/|x-y|\,dx\,dy$ and $C$ for the mean sum of the $\binom N2$ Coulomb costs in a symmetric law of intensity $\rho$. We determine the value in the characterization sense of [PC-1610](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610). The supremum of $(H-C)/J$ over these laws is $\Lambda_N$ by optimizing correlations at each fixed density. No radial ansatz, assumed optimizer radius or optimal map is needed.

Below $B_n$ is a finite real algebraic number defined only by $N$ and the integer $n\ge2$. We prove

$$B_n\le \Lambda_N\le B_n+\frac{1}{n}
\left(\frac{\sqrt3 N^2}{2}+\sqrt{2\pi}
+\frac{3\sqrt3}{2}(1+2\sqrt\pi)N^{2/3}\right).\tag{1}$$

Thus the running maxima of $B_2,\ldots,B_n$ give a convergent formula from below with an explicit tail bound. For any requested absolute error one can choose $n$ in advance and use real algebraic decision to isolate the finite maximum. The sizes are very large. This is neither a numerical improvement of a shell trial nor a closed elementary evaluation.

## 2. The algebraic problem

Use $8N$ abstract cubes of side $n$. Subdivide each into cells of side $h=n^{-3}$, so each cube has $n^{12}$ cells. Denote the total number by $M$. Write $i\sim j$ for two real cells of the same cube, allowing equality, and $d_{ij}$ for the distance of their centers in that cube. Put $b=\sqrt3 h$, $r=n^{-2}$. Introduce one extra index $0$ for escaped mass, which is never in the relation $\sim$.

Take nonnegative integer occupations $k=(k_0,\dots,k_M)$ with $\sum k_i=N$. Put probability weights on at most $M+1$ such vectors. Let

$$m_i=\mathbb E k_i,\qquad
q_{ij}=\tfrac12\mathbb E[k_i(k_j-\mathbf 1_{i=j})],\quad
J_h=\sum_{i=1}^M m_i^{4/3}/h.$$

All sums over $i\sim j$ below are ordered. The factor $1/2$ in $q$ therefore counts unordered pairs. Require $J_h\le1$. Set

$$H_h=\tfrac12\sum_{i\sim j}\frac{m_i m_j}{\max(d_{ij}+b,2r)},\qquad
C_h=\sum_{i\sim j}\frac{q_{ij}}{\max(d_{ij}-b,r)}.$$

Define

$$ B_n=\max\{H_h-C_h+\tfrac34(1-J_h)\}.\tag{2}$$

An empty real occupation is feasible and gives $3/4$. Each choice of at most $M+1$ configurations gives a compact constrained simplex of weights, possibly empty. The finite union includes all needed extrema. For prescribed $m_i$, minimize $C_h$ over all occupation laws with these means. An extreme minimizer has at most $M+1$ positive weights by the $M$ real mean constraints and normalization. Thus arbitrary occupation laws give no larger objective. To compute a maximum with real polynomial operations, replace each real $m_i$ by $z_i^3$, $z_i\ge0$, and each power $m_i^{4/3}$ by $z_i^4$. All distance coefficients are algebraic constants. Elimination of the real variables, or decision on rational thresholds and bisection, now suffices.

## 3. Two basic estimates

Dilation scales $H,C,J$ equally, so use $J=1$ for the upper bound. For a density $f$ of mass $m$ and $j=\int f^{4/3}$, Young's inequality with the kernel $\mathbf 1_{|x|<a}/|x|$ of $L^2$ norm $\sqrt{4\pi a}$ and Hölder give

$$2H(f)\le\sqrt{4\pi a}\,j^{3/2}+m^2/a.$$

Taking $a=m^{4/3}/j$ when $m>0$ yields $H(f)\le c m^{2/3}j$ with $c=(1+2\sqrt\pi)/2$. In particular $m\le1/8$ implies $H(f)\le(3/4)j$.

We also have $\Lambda_N>3/4$. Put one independent point uniformly in each of $N$ disjoint unit balls and symmetrize the labels. All inter-ball Hartree contributions cancel the expected inter-ball pair cost. The unit mass ball has potential $(3-|x|^2)/2$ inside by spherical integration, hence Hartree energy $3/5$ and $j=(3/(4\pi))^{1/3}$. Their ratio is greater than $3/4$. This attainable comparison is why a fixed number of large cubes suffices in (2).

## 4. Localization and upper bound

Consider a law with $J=1$ and $H-C\ge0$. Then $C\le H\le c N^{2/3}$. Translate a cubic partition of side $n$ by a uniform shift. Two points are separated with probability at most $\|x-y\|_1/n\le\sqrt3|x-y|/n$. Some shift thus has inter-cube Hartree contribution at most $\sqrt3 N^2/(2n)$. Keep only cubes of mass greater than $1/8$, hence at most $8N$ cubes. The sum of the intra-cube Hartree terms of all other cubes is bounded by $3/4$ times their contribution to $J$.

Assign the retained cubes to abstract blocks and all other particles to index zero, retaining the **joint** law of the occupation numbers. Cell averaging yields $J_h$ at most the contribution of the retained cubes to $J$ by Jensen's inequality. Thus the last term in (2) pays for the entire discarded intra-cube Hartree contribution. The real cube weights need not be integer, and inter-block correlations in the counts are unrestricted.

For distance $a$ between two points in real cells of a common cube, $|a-d_{ij}|\le b$. Hence

$$\max(d_{ij}+b,2r)\le (1+b/r)\max(a,2r),\qquad
a\le(1+2b/r)\max(d_{ij}-b,r).$$

Replacing the true intra-cube Hartree kernel by $1/\max(a,2r)$ loses at most $\sqrt{2\pi r}$ by the near part of Section 3. Replacing this by the cell kernel loses at most $(b/r)H$. Meanwhile $C_h\le(1+2b/r)C$, since all omitted pair costs are nonnegative. Consequently

$$H-C\le B_n+\frac{\sqrt3 N^2}{2n}+\sqrt{2\pi r}+\frac{b}{r}(H+2C).$$

Substitution gives (1) on taking the supremum. The assumption of nonnegative numerator causes no loss by Section 3.

## 5. Recovery of a symmetric continuum law

For any optimizing occupation law, conditional on its configuration assign particle labels uniformly, sample each real position independently uniformly in its cell and then add independent displacements uniform on the sphere of radius $r$. This also specifies what happens to two particles in the same cell. The intensity in each block is the convolution of its step density with a probability measure. Its contribution to $J$ is at most its share of $J_h$, by Jensen and translation invariance.

For two independent spherical displacements and pre-displacement separation $a$, their mean inverse final distance is

$$G_r(a)=
\begin{cases}
r^{-1}-a/(4r^2),&0\le a\le2r,\\
a^{-1},&a\ge2r.
\end{cases}$$

Indeed averaging the first shell gives $1/\max(r,u)$ at radius $u$ by integrating over the polar cosine. For $a>0$ the second average is $\int_{|a-r|}^{a+r} u/\max(r,u)\,du/(2ar)$. At zero it is $1/r$. Therefore

$$\frac1{\max(a,2r)}\le G_r(a)\le\frac1{\max(a,r)}.$$

The upper inequality for $r<a<2r$ is $(a-2r)^2\ge0$. The previous distance estimate now gives

$$\frac1{\max(d_{ij}+b,2r)}\le G_r(a)\le\frac1{\max(d_{ij}-b,r)}.$$

It follows that the recovered intra-block Hartree energy is at least $H_h$ and the intra-block pair cost is at most $C_h$, with no mesh penalty in this direction.

Let the real blocks separate by distances tending to infinity. Use one further ball of radius $R$ for index zero, at distance at least $R$ from all real blocks, sampling its points independently uniformly conditional on their count. As $R\to\infty$, all cross-block pair costs tend to zero, and so does the cost within that ball since $N$ is fixed. Its $J$ contribution is $O_N(1/R)$. Supports are disjoint. All extra Hartree terms are nonnegative.

If $B_n=3/4$, Section 3 suffices. Otherwise $H_h-C_h=B_n-\tfrac34(1-J_h)>0$ and $J_h>0$. The ratio of the recovered laws in the limit inferior is at least

$$\frac{H_h-C_h}{J_h}=\frac34+\frac{B_n-3/4}{J_h}\ \ge\ B_n.$$

In particular no division by the norm of the completely escaped configuration is used. The continuum optimizations allow all recovered laws. This proves the lower bound and completes the characterization.
