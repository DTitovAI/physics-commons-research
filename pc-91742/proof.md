# A cubic vertex bound for exact spherical multiplicities on a polyhedron

Denis Titov · [PC-91742](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91742) · finiteness and a growth bound

**Theorem.** For every integer $\ell\ge1$,

$$
(\ell+1)^2\le V_3(\ell)\le(2\ell+1)\left(\ell+1+\left\lfloor\frac{\ell^2}{4}\right\rfloor\right).
$$

In fact the Cartesian product of the cycle and path of the indicated sizes works. Choose any $y_0=1$ and $0<y_{h+1}/y_h\le 10^{-4}$ for $0\le h<\ell$. The distinguished squared frequencies can be chosen to be $1-y_h$ for $0\le h\le\ell$. Every vertex mass and every edge stiffness is strictly positive. For $\ell=0$ an ordinary tetrahedron suffices.

The lower bound counts modes. The construction for the upper bound uses a different tuning problem in each group of rows. Every prescribed frequency is simple in each angular sector that should see it. Thus within a rotation-invariant family the constraints are scalar, even for a level of high multiplicity.

## 1. A provisional pencil

Use a symmetric real matrix $H$ with negative edge entries and free diagonal, and a diagonal matrix $D>0$. Work first with the pencil $H-\lambda D$. We convert it into a mass and spring network in Section 5.

Let $p=2\ell+1$ and use rows of length $p$ indexed cyclically around the cylinder. The unit cycle Laplacian acts on angular order $m$ by

$$
t_m=2-2\cos(2\pi m/p),\qquad 0\le m\le\ell.
$$

These numbers increase strictly. The real sectors occur once at $m=0$ and twice (cosine and sine) otherwise. All radial entries below are identical at each angular position. Write $\lambda_h=-y_h$.

Start with disjoint groups of consecutive rows $i=0,\ldots,\ell$. Group $i$ has a central row followed outward by $\lfloor(\ell-i)/2\rfloor$ auxiliary rows. The total is $R=\ell+1+\sum_{n=1}^\ell\lfloor n/2\rfloor=\ell+1+\lfloor\ell^2/4\rfloor$. At this stage only central rows carry unit cycle Laplacians. At each angular position within group $i$ the other rows form a path attached to the center. Its matrix is $Q_i>0$, its mass matrix is the identity and the attachment entry is $-b_i$. The central diagonal before adding the cycle is $d_i$, with mass $M_i>0$. A missing path simply contributes zero to all relevant sums.

We want the path to have

$$
b_i^2 e_1^T(Q_i-\lambda I)^{-1}e_1
=\sum_{j\in J_{\ell-i}} A_{ij}\frac{q_{ij}}{q_{ij}-\lambda},
\qquad q_{ij}>0,\qquad A_{ij}>0.
$$

The index set $J_{\ell-i}$ consists of the positive even integers up to $\ell-i$. Suppress the first subscript on the poles for the next paragraph.

Here is a finite proof of realizability. Put $b_i^2=\sum_j A_{ij}q_j$. On the distinct points $q_j$ use probability weights $A_{ij}q_j/b_i^2$. Orthonormalize $1,x,\ldots,x^{k-1}$ for $k$ points with initially positive leading coefficients. Multiplication by $x$ is positive definite and tridiagonal in that basis by symmetry and degree. Each successive upper diagonal entry is positive by the leading coefficients. Negate the odd-degree polynomials to make these entries negative. The first basis vector is still the constant one. The spectral representation of this multiplication operator gives exactly the displayed resolvent. This construction depends smoothly on positive weights and distinct positive poles since every normalization before degree $k$ is nonzero.

## 2. One pole supplies two consecutive increments

Eliminating the path for $\lambda<0$ gives the scalar Schur complement $t_m-F_i(\lambda)$, with

$$
 F_i(\lambda)=M_i\lambda-d_i+
 \sum_{j\in J_n} A_{ij}\frac{q_{ij}}{q_{ij}-\lambda},
 \qquad n=\ell-i,\qquad J_n=\{2,4,\ldots,2\lfloor n/2\rfloor\}.
$$

We require
$$
 F_i(-y_{i+r})=t_r,\qquad 0\le r\le n. \tag{1}
$$
For $n=0$ take $M_\ell=1$ and $d_\ell=-y_\ell$, keeping this diagonal adjustable. Otherwise write $Y_r=y_{i+r}$ and $w_r=t_r-t_{r-1}>0$ for $1\le r\le n$. Consecutive $w$ ratios lie in $[1/3,3]$. Indeed $w_r=4\sin(\pi/p)\sin((2r-1)\pi/p)$, and neighboring arguments are $2\pi/p$ apart in $[\pi/p,\pi-\pi/p]$. Concavity of sine from either endpoint of $[0,\pi]$ gives both bounds.

Use parameters $d_i,x_1,\ldots,x_n$, taking $w_r/2\le x_r\le 3w_r/2$. Let
$$
 M_i=x_1/Y_0,\qquad
 A_{ij}=x_j+x_{j+1},\qquad q_{ij}=Y_j x_j/x_{j+1}\quad(j\in J_n).
$$
If the final $j$ equals $n$, put $x_{n+1}=x_n$ throughout. This duplicate is not an extra variable. The ratios $c_j=x_j/x_{j+1}$ lie between $1/9$ and $9$. Consecutive poles in this list decrease by a factor at most $81\delta^2<1$ where $\delta=10^{-4}$, so they are distinct.

At row $r$ the $j$-term equals
$$
 H_{jr}=(x_j+x_{j+1})\,\frac{c_jY_j}{c_jY_j+Y_r}.
$$
At $r=j$ it is **exactly** $x_j$. Replace it provisionally by $0$ at $r<j$ and by $x_j+x_{j+1}$ at $r>j$. Also retain the mass term only at row zero. With $e_r$ denoting the true value minus this approximation,
$$
 F_i(-Y_0)=-x_1-d_i+e_0,\qquad
 F_i(-Y_r)=-d_i+\sum_{a=2}^r x_a+e_r\quad(1\le r\le n).
$$
Thus the approximate successive increments are simply $x_1,\ldots,x_n$. This is what saves every second auxiliary row.

### Existence and an invertible derivative, uniformly in the order

Use $\|u\|_w=\max_{1\le j\le n}|u_j|/w_j$. For $r\ne j$ the absolute term error is at most $54 w_j\delta^{|r-j|}$. Indeed the height is at most $6w_j$, and the smaller fraction (the response to the left, its deficit to the right) is at most $9\delta^{|r-j|}$. Its directional derivative in any direction $\|u\|_w\le1$ is bounded by six times that error bound. The relative derivative of the height has magnitude at most 2 and $|D_u\log c_j|\le4$, while each fraction has logarithmic derivative in $\log c_j$ of magnitude at most one. The error on the diagonal and its derivative both vanish. The discarded mass term has magnitude at most $1.5 w_1\delta^r$ for $r\ge1$, with derivative bounded by $w_1\delta^r$.

Put $W_0=w_1$ and $W_r=w_r$ for $r\ge1$. We have $w_j/W_r\le3^{|j-r|}$. Summing in both directions gives
$$
 |e_r|\le B W_r,\qquad |D_u e_r|\le6 B W_r,\qquad
 B=1.5\delta+108\frac{3\delta}{1-3\delta}<0.033.
$$
This includes $r=0$ where the mass has no error. Set $E_r=e_r-e_{r-1}$ for $1\le r\le n$. Since $W_{r-1}/w_r\le3$, we get $\|E\|_w\le4B<1/2$ and $\|DE\|_w\le24B<1$ in induced norm.

The map $x\mapsto w-E(x)$ contracts the closed box into its interior. Its fixed point solves all successive differences in (1), and $d_i=-x_1+e_0$ fixes the first equation. The derivative of the differences is $I+DE$ and the first equation has derivative $-1$ in $d_i$. This proves that the full interpolation derivative is invertible. The proof also covers $n=1$ when the sum over poles is empty.

### A limitation of this particular tuning scheme

In the decoupled one-center architecture, a path with $k$ auxiliary rows gives at most $k$ resolvent poles and at most $2k+2$ independent scalar parameters including the central mass and diagonal. To interpolate $n+1$ arbitrary nearby levels with full derivative rank one needs $2k+2\ge n+1$. Thus $\lfloor n/2\rfloor$ is the least possible $k$ for this per-group full-rank condition. This parameter observation gives no lower bound for general polyhedra.

## 3. Counting the low roots

$F_i$ is strictly increasing for $\lambda<0$ since its derivative is $M_i+\sum_j A_{ij}q_{ij}/(q_{ij}-\lambda)^2>0$. Each group therefore has at most one eigenvalue in that interval in a given sector. For $m\le\ell-i$ it has the root $\lambda_{m+i}$. For $m>\ell-i$, one has $t_m>F_i(\lambda_\ell)$, excluding every root at or below $\lambda_\ell$. The eliminated matrices are positive there. This counts all low eigenvalues, with no hidden pole or omitted path eigenvector.

In one copy of sector $m$, the list up to $\lambda_\ell$ is exactly $\lambda_m,\ldots,\lambda_\ell$, all simple. At a specified pair $(m,h)$ with $0\le m\le h\le\ell$ the only singular group is $i=h-m$. This observation will also keep the constraints independent.

## 4. Turning on all the missing edges

Fix the chosen levels. Join the last row of each group to the first row of the next by entries $-\eta$ in matching columns. Add the cycle Laplacian of stiffness $\eta$ to each noncentral row. All other entries retain the same parametrizations. In one copy of sector $m$ write the radial matrix as $H_m(\eta,x)$, where $x$ lists all adjustable variables in (1), including $d_\ell$. The mass matrix on the rows is $D(x)$. Impose all the equations

$$
 G_{mh}(\eta,x)=\det\big(H_m(\eta,x)-\lambda_h D(x)\big)=0,
 \qquad 0\le m\le h\le\ell.
$$

At $\eta=0$, each determinant is a product over groups. In its differential with respect to $x$ only the derivative of the single vanishing factor contributes. By path elimination this is $-d_xF_{h-m}(\lambda_h)$ times the nonzero path determinant. The other groups supply nonzero multipliers. Grouping the equations by $h-m$ therefore gives exactly the invertible interpolation derivatives of Section 2 up to nonzero row scalings. There are $(\ell+1)(\ell+2)/2$ constraints and as many variables.

The matrices extend smoothly to signed $\eta$ near zero before imposing the edge signs. The implicit function theorem gives an exact solution $x(\eta)$ for every sufficiently small $\eta>0$. Positive parameters stay positive. Eigenvalues in each sector vary continuously by diagonal mass normalization. At zero coupling, take disjoint small intervals about the prescribed levels with endpoints in gaps, including a gap above the last level. By continuity, the previous counts in these intervals and below their upper cutoff persist. The equations pin every occupied interval to its designated root. This excludes both splitting and additional low modes. Level $h$ occurs once at order zero and twice for each order from 1 to $h$, as required.

## 5. Geometry and physical weights

The support graph now is $C_p\square P_R$, with $p\ge3$ and $R\ge2$. Nested polygons give a planar drawing. After deleting one vertex in each of two rows every row remains connected and every neighboring pair of rows has a surviving vertical edge. After deleting up to two vertices from one row, some column is intact throughout the cylinder. Every surviving vertex of the damaged row connects vertically to an intact row, and all intact rows meet that column. Thus the graph is 3-connected.

For the whole pencil let $u>0$ satisfy $Hu=\lambda_0 Du$. Such a ground vector exists by Perron–Frobenius applied to $cI-D^{-1/2}HD^{-1/2}$ for large $c$, using the connected support. Set

$$
 m_v=D_{vv}u_v^2,\qquad w_{vw}=-H_{vw}u_v u_w\quad(vw\text{ an edge}).
$$

The matrix $\operatorname{diag}(u)(H-\lambda_0 D)\operatorname{diag}(u)$ has zero row sums and off-diagonal entries $-w_{vw}$. It is precisely the desired spring Laplacian. The corresponding mass congruence has diagonal $m_v$. Thus the squared frequencies are the generalized eigenvalues shifted by $-\lambda_0=1$, with all multiplicities unchanged. This proves the theorem.

## Scope and sources

[Bernhard Mueller's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/20422) explicitly allows an answer to any part. The [pinned examples](https://github.com/FloatingPragma/physics-commons/tree/4767ee034b70301f27d9c0eff60f99080863ccef/problems/polyhedra) give better small orders. The all-order planar construction described there allows a separating vertex. [Mueller, #21298](https://github.com/OpenRSI-Foundation/physics-commons/issues/21298) gives the sharp count when 3-connectivity is dropped.

[Qingyun Qian, #20848](https://github.com/OpenRSI-Foundation/physics-commons/issues/20848) also answers (a). The [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/df5e8e3ea20f06572a9fe27bf16f3026bdf86466/problems/mathematical-physics/PC-091742-spherical-spectrum/submission/solution.md) uses up to $256\ell(\ell+1)^2(2\ell+1)$ vertices with equally spaced squared frequencies. Both constructions use a cylinder, angular sectors, positive rational interpolation and exact continuation. Qian interpolates in the angular parameter with $256\ell(\ell+1)$ columns. Here we interpolate in spectral energy, use exactly $2\ell+1$ columns, and control two consecutive increments per auxiliary pole. The new count is $\ell^3/2+O(\ell^2)$ under the problem's freedom to choose the levels. We do not obtain this count for equally spaced levels.

The proof here gives a 3-connected family for every order. It leaves the quadratic growth question (b) and the minimum at order five (c) open. There is no bound here on mass or stiffness contrast.

For the standard inverse Jacobi procedure see [these notes, Section 3.4](https://www.dam.brown.edu/people/menon/publications/rmt-2021.pdf#page=53). The [local numerical test](check.py) reconstructs the physical weights and checks sector counts by inertia. It has no role in the existence argument.
