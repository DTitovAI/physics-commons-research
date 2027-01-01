# A 44-spin threshold and a sharp size law for degree-nine Ising decorations

**Denis Titov · PC-90165**

The [task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90165) asks to beat two fixed references by the specified margin at **one** degree budget. At nine neighbours we obtain a planar ferromagnet with 44 sites, 132 bonds and 88 faces per period. The [pinned evaluator output](check_output.txt) gives

$$
4.48497684531672155553 \le \theta_c \le 4.48497684531672155554,
\qquad \theta_c=k_B T_c/J.
$$

The larger reference upper endpoint plus $1/50$ is below $4.484963991812$. The difference exceeds $0.00001285350$.

[Qingyun Qian, #2089](https://github.com/OpenRSI-Foundation/physics-commons/issues/2089) and [Numaro.tech, #2389](https://github.com/OpenRSI-Foundation/physics-commons/issues/2389) already passed, with higher temperatures at 62 and 164 sites respectively at this budget. We study the **cost in spins**. In the family defined below, which includes both of those degree-nine examples, 44 is the minimum passing cell size. We also determine the sharp power of the best temperature deficit from the limiting temperature over all tree shapes in this family. The claims about cost refer to the prescribed period and grammar. Neither the temperature nor the cell size is claimed to be globally optimal among planar networks.

## 1. The class and the witness

Use the [triangular layout of Qian](https://github.com/QingyunQian/OpenProblemHunter/tree/d1dbd440e1d500cd6113fd6b21cd7b4b69db35ed/problems/PC-090165-planar-ising) with the [central recursion of Numaro.tech](https://github.com/unnir/pc-90165-ising-networks/tree/6dccad52851576f3259e02984c6c98674086d21a). Edges run in directions $(1,0),(0,1),(1,-1)$ and their negatives. Periods $(1,1),(-1,2)$ have index three. Each upward face $(i,j),(i+1,j),(i,j+1)$ has colour $i+2j$ modulo three. Every vertex touches one such face of each colour, and each original edge belongs to exactly one upward face. Insert a variable patch in colour zero, a single star in colour one and nothing in colour two. The cost outside the variable patch is four spins.

A patch adds no copies of its boundary edges. A star joins a new centroid to the three corners. A ring creates an inner triangle, joining each new point to the two endpoints of the corresponding outer side. Use cyclic barycentric weights $(3,3,1)/7$ with the smallest weight opposite that side. In an equilateral drawing these give the three vertices of a concentric reversed triangle strictly inside the medial triangle. The three triangles on the outer sides have disjoint interiors, and the remaining annulus consists of the three triangles at the old corners. Affine maps transport this subdivision. The following rules specify all allowed choices.

* $E$ is empty, $S$ is a bare star.
* $G(P)$ is a ring with $P$ in its central triangle. Write $R=G(E)$.
* $F(A,B,C)$ is a ring with a star in its central triangle and children $A,B,C$ in the three triangular faces made by that star, in cyclic order.
* $Q$ is Qian's fixed 18-spin end patch. Insert a ring $U$, a ring $V$ in $U$, then a bare ring in $V$. For each oriented side $(a,b)$ of $U$ and corresponding point $w$ of $V$, make three successive stars with centres $p,r,t$ in $(a,b,w),(w,a,p),(p,w,r)$ respectively. This is the adjacency rule of Qian's [patch18](https://github.com/QingyunQian/OpenProblemHunter/blob/d1dbd440e1d500cd6113fd6b21cd7b4b69db35ed/problems/PC-090165-planar-ising/build.py).

Allow all finite expressions. In particular $F(Q,Q,Q)$ gives the 62-spin example and four complete generations of $F$ ending in $E$ give the 164-spin example. Ring insets do not affect the interaction graph.

Every patch adds at most two neighbours per terminal. A ring point in $G$ has degree at most six. In $F$ a ring point has at most $4+1+2+2=9$ and the centre has at most $3+3\cdot2=9$. In $Q$ the $U$ points have degree $4+2+2+1$, the $V$ points $4+3+2$ and the innermost points four. The side stars have degree at most five. Lattice sites have degree at most $6+2+1=9$. The finite insertions preserve simplicity, connectivity and bounded triangular faces in the lift. Every edge carries the same $J>0$ and there is no field.

Our patch is

$$
F\big(F(S,R,R),\ F(S,R,F(E,E,E)),\ F(R,R,R)\big).
$$

The three children cost $11,12,13$, the parent adds four, and the exterior adds four. [construct.py](construct.py) reduces coordinates $((2i+j)/3,(j-i)/3)$ modulo one and records differences of integer parts as shifts. The submitted [network](submission/network.json) uses straight bonds.

## 2. Exact recursion including unequal children

Put $z=\exp(-2/\theta)$. Use weights 1 and $z$ for equal and unequal spins. For a patch, divide each partition sum at fixed boundary by the all-plus sum. By spin flip it suffices to track the three possible single-minus ratios. Cyclic symmetry gives a scalar. Even without cyclic symmetry of the interior, the outer ring gives a scalar. In the notation of #2389, if the three inner ratios sum to $L$, the scalar equals

$$
H_z(L)=\frac{1+z^2 L}{1+z^2 L+(z^{-1}-z)^2}.
$$

Indeed the two outer conditions give sums $1+z^6+(z^4+z^6)L$ and $z^2(1+z^2)(1+z^2L)$ by pairing the eight inner assignments under reversal. Thus $E,S,G$ give respectively $1,s(z)=z/(1-z+z^2),H_z(3r)$ with input $r$ for $G$.

For three independent ratios $a,b,c$, the central star has uniform sum $1+z^3abc$. The defect between faces $a,b$ gives $zab+z^2abc$ by the two choices of its centre. Consequently the parent ratio is

$$
F_z(a,b,c)=H_z\left(\frac{z(ab+bc+ca)+3z^2abc}{1+z^3abc}\right). \tag{1}
$$

For $Q$, compute the ratio on $U$ by fixing its three spins and summing the 15 inner spins. The core has cyclic symmetry. Apply $H_z$ to three times this ratio. Each bond between two points of $U$ is counted in its outer ring only. [finite.py](finite.py) performs this sum by conditioning first on $V$, after which the three side groups and the innermost ring are independent.

For an outermost patch ratio $r$, put

$$
u(d)=\frac{1-z^2d}{1+3z^2d},\qquad
\Phi(z,r)=3\big[u(1)u(s(z))+(u(1)+u(s(z)))u(r)\big]-1.
$$

The transition is $\Phi=0$, with positive sign on the ordered side. Here is a verification of the reduction used in #2389. The hypotheses of [Cimasoni and Duminil-Copin, Theorem 1.1](https://arxiv.org/abs/1209.0951) hold by the embedding and weights above. Its even-subgraph polynomial gives sign $+1$ to trivial winding parity and $-1$ to the other three parities. These signs are the Fourier combination with coefficients $-1/2$ for periodic boundary conditions and $+1/2$ for each of the other three twists. In each lifted face the weights including its original edges are proportional to $1,z^2d$, equivalently to $1+u(d)(s_1s_2+s_2s_3+s_3s_1)$. The omitted factors are positive and twist independent. Average the three-factor product over the eight lattice spin assignments and take the twist combination. In subset-mask order its coefficients are $(1,0,0,-3,0,-3,-3,0)$ as checked by the 32 assignments in [construct.py](construct.py). This gives $-\Phi$. The even-subgraph polynomial is positive at high temperature and its unique zero gives the infinite-volume transition.

## 3. A lower bound for all cells of size at most 43

All inputs are positive and at most one. The upper bound also follows by expanding ferromagnetic edge factors as a positive multiple of $1+\tanh(1/\theta)s_i s_j$. After summing internal spins, every surviving monomial is maximized by the all-plus terminals. For $0.64\le z\le0.65$, equation (1) is increasing in each input. For example the derivative of the argument of $H_z$ with respect to $a$ is

$$
\frac{z(b+c+3zbc-z^3 b^2c^2)}{(1+z^3abc)^2}>0 .
$$

The argument of $H_z$ also increases with $z$, since its derivative in $z$ has numerator $(ab+bc+ca)(1-2z^3abc)+3zabc(2-z^3abc)$. Both $H_z$ and $s$ are increasing in their respective inputs here, including $z$. The function $\Phi$ decreases with both $z$ and $r$.

At fixed $z$, let $d_m$ be the smallest scalar achievable with at most $m$ added spins. Take the minimum over the following eligible entries, omitting negative budgets.

1. $1$ and, for $m\ge1$, $s(z)$ and $d_{m-1}$.
2. The $Q$ ratio when $m\ge18$, and $H_z(3d_{m-3})$ when $m\ge3$.
3. $F_z(d_i,d_j,d_k)$ over $i\le j\le k$ with $i+j+k=m-4$.

Monotonicity proves this recurrence in both directions. Spare budget may be assigned to any child and the three arguments are symmetric. It covers arbitrarily uneven branches.

At $\theta=4.48496$, [finite.py](finite.py) bounds $d_{39}$ from below and finds $\Phi(z,d_{39})<-0.000099$. Every cell costing at most $4+39$ therefore has its transition below this temperature. It is below the evaluator threshold. For the displayed 44-spin patch at $\theta=4.48497$, $\Phi>0.0000041$. The [rational output](finite.txt) uses adjacent alternating Taylor sums of orders 27 and 28 for the exponential and outward grid rounding to units of $10^{-19}$. For the $Q$ core the numerator and denominator are positive-coefficient sums evaluated at opposite endpoints. The independent [full graph check](check_output.txt) uses the benchmark's exact winding polynomial. Together these establish the asserted minimum.

## 4. Sharp rate over all finite expressions

Let $\theta_M$ be the greatest critical temperature in this class with cell size at most $M$. Define $f_z(r)=F_z(r,r,r)$. On the above $z$ interval its fixed point $r_*(z)$ is unique. Indeed $0<H_z'(L)\le z^2/4$ by $(1+D)^2\ge4D$ for $D=(z^{-1}-z)^2$. Thus the sum of the three input derivatives of (1) is at most $3(0.65)^2(2\cdot0.65+3\cdot0.65^2)/4<0.82$. The unary derivative is at most $3(0.65)^2/4$. The fixed point increases with $z$. Hence $\Phi(z,r_*(z))$ is strictly decreasing. Its zero corresponds to

$$
4.49475020323 < \theta_* < 4.49475020324,
$$

the degree-nine limit located in #2389. For reproducibility, [finite.py](finite.py) checks the two signs by 48 outward-rounded iterates starting at 0 and 1, which bound the fixed point by monotonicity.

At $z_*=e^{-2/\theta_*}$ fix $r_*=r_*(z_*)$ and $c=f'_{z_*}(r_*)/3$. We claim

$$
\theta_*-\theta_M=\Theta(M^{-\alpha}),\qquad
\alpha=-\log_3(3c),\qquad 1.345<\alpha<1.347. \tag{2}
$$

All the caps $1,s(z_*),Q$ are strictly above $r_*$. So is $H_{z_*}(3r_*)$. The rational brackets in [finite.py](finite.py) give $0.62424<r_*<0.62425$ and $0.63852<Q<0.63853$ for the cap ratio. The script also brackets the derivative by differentiating $f_z(r)=H_z(3r s(zr))$ and compares its thousandth power to $3^{-1345},3^{-1347}$.

Inductively every finite tree has scalar strictly above $r_*$ at this temperature. Prune at every unary root encountered from the top, treating the entire unary subtree as a leaf. Every resulting leaf has error $r-r_*$ bounded below by a common positive constant by the strict inequalities just proved. The remaining tree is full ternary.

For a ternary node let $x_i$ be its children's errors, $S_0=\sum_i x_i$, and $y$ its own error. On $[0,1-r_*]^3$ there exists a finite $K\ge0$ with

$$
y\ge \frac{c S_0}{1+K S_0}.
$$

Indeed $y=cS_0+O(S_0^2)$ at zero by symmetry and smoothness, and $y>0$ elsewhere. Hence $(cS_0/y-1)/S_0$ is bounded above. Choose $B\ge K/(1/3-c)$ and $h(x)=x/(1+Bx)$. Monotonicity and concavity give

$$
h(y)\ge\frac{cS_0}{1+(K+Bc)S_0}
\ge \frac{cS_0}{1+BS_0/3}
\ge c\sum_i h(x_i).
$$

This retains the exact linear multiplier at every depth. With $L$ leaves at depths $d_j$, the root error dominates a positive constant times $\sum_j c^{d_j}$. By $\sum_j3^{-d_j}=1$ and convexity of $v^{1+\alpha}$, this is at least $L^{-\alpha}$. There are $(L-1)/2$ ternary nodes, each costing four spins. Thus $L\le M$, including when pruning collapses the tree to a single leaf.

Conversely, complete depth $k$ with empty leaves costs $2\cdot3^k+2$. The errors at $z_*$ decay geometrically by contraction, hence are summable. Since $x_{j+1}=3c x_j+O(x_j^2)$, the product of the successive ratios $x_{j+1}/(3c x_j)=1+O(x_j)$ converges to a positive finite value. The complete-tree error is therefore of order $(3c)^k$. Take the largest affordable depth.

Finally, $-\Phi(z_*,r)$ is comparable to $r-r_*$ on $[r_*,1]$ by the explicit nonzero derivative. On the compact temperature band from 4.48496 to $\theta_*$ all finite expression ratios have uniformly bounded first derivatives in temperature. This follows by differentiating recursively, using the uniform input contractions above and bounded explicit derivatives of the maps and caps. Thus a cell whose root is in that band has temperature deficit at least a constant times its scalar error. Roots below the band already satisfy the lower bound. For the complete trees, ratios increase with temperature on this band and the explicit negative temperature derivative of $\Phi$ at fixed ratio is bounded away from zero. The complete trees pass the lower endpoint for sufficiently large depth by convergence there to $r_*(z)$ and the strict sign. The mean value theorem supplies the reverse estimate for them. This proves (2).
