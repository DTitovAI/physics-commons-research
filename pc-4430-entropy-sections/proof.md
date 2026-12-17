# A logarithmic boundary in interior-meeting planes and a facet alternative

Denis Titov · Independent researcher

## 1. Statements

Use the [basis (B)](coordinates.md). All logs are base two unless marked $\ln$. Let $E=\{2,3,5,6\}$, $P_0=\sum_{i\in E}D_i$, and $L=\log(1/y)$. Let $s_i>0$ for $i\notin E$. Set
$$
 S=\sum_{i\notin E}s_i r_i,\qquad R=\tfrac14\sum_{i\in E}r_i,\qquad
 h(x,y)=S+yR+xv.
$$
One explicit choice is all $s_i=1$. Intersect $\mathrm{span}\{S,R,v\}$ with $H=h(ABCD)=1$. This is an affine two-plane meeting the relative interior of the normalized body.

**Theorem 1.** In this plane a true boundary arc is
$$
\frac{h(g(y),y)}{H(S)+y+4g(y)},\qquad 0\le y\le y_0,
\quad g(y)=\max\{x:h(x,y)\in K\}.
$$
For small $y>0$,
$$
 \left(\tfrac1{16}-o(1)\right)\frac{yL}{\log L}
 \le g(y)\le \left(\tfrac12+o(1)\right)yL . \tag{1}
$$
The same bounds after division by $y$ hold for **every** supporting slope of $g$ at $y$. The graph is nonsemialgebraic in every right neighborhood of zero. Its inverse has tangent zero there but has no pointwise remainder $O(x^{1+\alpha})$ for any $\alpha>0$.

For fixed sufficiently small $y_0$ and $b\downarrow0$, the number of distinct supporting lines needed to touch the graph at every point of $[b,y_0]$, if finite, is at least
$$
(1-o(1))\frac{\ln L_b}{\ln\ln L_b},\qquad L_b=\log(1/b).\tag{2}
$$
The same bound applies to the number of affine pieces in any exact polygonal description. Each positive-parameter point lies on the boundary of the full cone with **all elemental Shannon inequalities strict**.

**Theorem 2.** If the segment-free arc asked for in PC-4430 exists in no admissible plane, true non-Shannon facets must cover a relatively open dense subset of the positive-coordinate upper boundary defined in §5. In particular arbitrarily near the cusp there must be infinitely many distinct such facets, with normal vectors that can be quantitatively separated by their slopes. This is about full-dimensional facets in the boundary of the cone, not facets of a projection.

Neither (1) nor (2) rules out intervals of linearity on a dense open set. The two theorems give a partial answer.

## 2. From a scalar budget to an exact section

For $t>0$ let
$$
F(t)=\max\{X(h):h\in K,\ H(h)=1,\ P_0(h)\le t\}.
$$
We use the scalar bounds
$$
(1/16-o(1))\,t\log(1/t)/\log\log(1/t)\le F(t)
\le (1/2+o(1))\,t\log(1/t).\tag{3}
$$
Credit for the two orders with these constants belongs to previous work. See [Mergen, Theorem 1](https://www.gokhanmergen.com/agentic-information-theory/papers/entropy-region-double-markov-ingleton.pdf), and [DFZ, Theorem 10](https://arxiv.org/abs/1104.3602) for the outer inequalities. The [separate derivation](witness.md) gives a short proof using the variable-degree binary lift and a translated shell. Inequality (3) is for a budget, without needing equality of the defect. The new step is to transfer this information to an affine section with ten predetermined free coordinates and to genuine facets.

All $D_i$ are nonnegative on $K$ and bounded by $H$. The point $h(0,y)$ belongs to $K$ for $y\ge0$. By the first Zhang–Yeung inequality in these coordinates, $X\le D_1+D_2+D_3$ (the $k=1$ case of [DFZ, (80)](https://arxiv.org/abs/1104.3602)). Thus the maximum $g$ exists by closedness and is bounded for bounded $y$. It is concave by convexity and nondecreasing by adding $R$. Write $c=\min s_i>0$ and take $C=H(S)+1+4(s_1+1)$.

For $0<y\le1$ one has the **two-sided comparison**
$$
c F(y/c)\le g(y)\le C F(y/C).\tag{4}
$$
For the lower bound take a maximizing profile in $F(y/c)$, symmetrize under the two swaps $A\leftrightarrow B,C\leftrightarrow D$ and multiply by $c$. This preserves the scaled $X$ and makes the four charged coordinates equal, each at most $y/4$. Every other coordinate $D_i$ is at most $c$. Add nonnegative multiples of the fourteen entropic columns to fill the prescribed coordinates exactly. This keeps $X$ fixed. For the upper bound $H(h(g(y),y))\le C$. Add a multiple of $r_1$ to reach $C$ and divide by $C$. This preserves the two relevant values before division. This proves (4) and transfers (3) including its leading constants. The outer inequalities in the witness proof also give $g(0)=0$.

## 3. The plane and interior

The three spanning vectors are independent by (B). On $H>0$ the chart $h\mapsto h/H$ from the affine $(x,y)$ chart to the indicated two-plane is projective and one-to-one. Its inverse on the image first divides the normalized vector by $D_1/s_1$. Both charts preserve lines and segments on this domain. Continuity of $g$ at zero follows from (1), and elsewhere from concavity. Every point on the displayed arc has arbitrarily close outside points at increased $x$. Thus the arc is on the relative boundary of the section and on the full normalized boundary. It is an embedded interval.

A shared bit on $A,B$ only gives an entropic vector $u$ with $X(u)=-1$. For fixed $y>0$, $h(0,y)$ has strictly positive coefficients on all fourteen $r_i$. For sufficiently small $\epsilon>0$, $h(-\epsilon,y)$ is a positive combination of $u$ and all fourteen $r_i$, by subtracting $\epsilon D_i(u)$ from those coefficients. These fifteen vectors form a basis. This is an interior point even before normalization.

For strictness at $x=g(y)>0$ observe that each elemental Shannon row is nonnegative on $v$ and on the fourteen columns. A nonzero row must be positive somewhere on this basis. Every coefficient of $h(g(y),y)$ is positive. This also proves strictness for all nonzero Shannon-cone dual vectors.

## 4. Slopes and how far a segment can extend

A supporting slope $m$ of the concave function $g$ at small $y>0$ satisfies, with $t=y L^2$,
$$
 \frac{g(t)-g(y)}{t-y}\le m\le\frac{g(y)}y .
$$
Here $\log(1/t)=L-2\log L\sim L$. The subtracted term in the left quotient is $O(1/L)$. This proves the two bounds on all slopes. In particular the inverse exists near zero, has derivative zero at zero and fails the stated remainder since $g(y)\le O(yL)$. A positive semialgebraic germ has leading behavior $a y^q$ with $0<a<\infty$ and rational $q$ by the one-variable Puiseux theorem. The bounds instead force $\log g(y)/\log y\to1$ and $g(y)/y\to\infty$. Alternatively, if a nonzero polynomial vanished on the graph, divide its substitution $x=y(g(y)/y)$ by the lowest occurring power of $y$. The resulting nonzero leading polynomial in $g(y)/y$ cannot tend to zero, while all higher terms do. A semialgebraic graph with empty interior would lie in a finite union of polynomial zero sets by its sign description. The projective change of chart preserves semialgebraicity.

If $[a,b]$ is an affine piece with $0<a<b$ small, the same slope at the endpoints gives
$$
 L_a/\log L_a \le (8+o(1)) L_b .\tag{5}
$$
Consequently $L_a\le (8+o(1)) L_b\log L_b$ by monotonicity and asymptotic inversion of $u/\log u$. In $z=\ln L$ coordinates each step towards smaller $y$ has length at most $\ln z+O(1)$ with $z$ taken at the start. The total distance to reach $z_b=\ln L_b$ is $z_b-O(1)$. Division by $\ln z_b+O(1)$ proves (2). A supporting line meeting the graph twice coincides with it between the contacts. A finite family covering the graph therefore yields such a partition.

## 5. What failure of strict curvature would imply

On the open positive orthant $U$ in fourteen dimensions define
$$
G(d)=\max\{x:xv+\sum_i d_i r_i\in K\}.
$$
This is finite by Zhang–Yeung, continuous by concavity, homogeneous, and nondecreasing coordinate by coordinate. It is positive everywhere on $U$ by scaling the min/max example with independent fair input bits and filling all deficits with the entropic columns. That example has $X=2H_2(1/4)-3/2>0$.

Suppose **no** admissible plane has the requested arc. For every line interval in $U$ with base point $q$ and direction $e$ linearly independent, $G(q+te)$ must be affine on some nontrivial subinterval. Otherwise normalize the graph in the three-dimensional span of $v,\sum q_i r_i,\sum e_i r_i$ as in §3. The linear functional on the $d$ coordinates taking $q$ to 1 and $e$ to 0 supplies the inverse chart. The plane meets the interior by the shared-bit construction, and the graph would give a segment-free boundary arc.

Fix any open ball in $U$. Choose a nonempty product of open balls of $(q,e)$ such that $q,e$ are independent and $q+te$ stays in the original ball for $|t|\le1$. This parameter space is covered by countably many relatively closed sets, one for each rational $-1<a<b<1$, imposing equality at the midpoint of $[a,b]$ in the concavity inequality. Continuity gives closedness. By Baire, one such set has interior. The invertible linear change $(q,e)\mapsto(q+ae,q+be)$ therefore gives two open balls of endpoints with equality for **all** cross-pairs.

To see why this forces a facet, take a supporting affine majorant at the midpoint of the two centers $u,w$. For every sufficiently small vector $t$, the pair $u+t,w-t$ has the same midpoint and equality there. Both endpoints must touch this same majorant. It follows that $G$ is affine on a ball within the original ball. Homogeneity forces the affine constant to be zero. The linear majorant $p\cdot d$ is valid on $U$, with $p_i\ge0$ by monotonicity. The inequality $X\le p\cdot D$ extends to the whole cone by adding tiny positive multiples of the fourteen columns and taking a limit. Its equality set contains the graph over an open fourteen-dimensional ball, hence is a facet. Its row is negative on $v$.

The union of these open patches is dense. In fact there are at most countably many distinct such facets since their disjoint open sets of equality contain distinct rational points. To quantify accumulation, take $d$ on the ray of budgets in §2, i.e. $d_i=s_i$ off $E$ and $d_i=y/4$ on $E$. For the full-graph supergradients $p$ there, $\sum_{i\in E}p_i/4$ is a supporting slope of $g$. Given any finite selection of sufficiently separated scales, the slope bounds of §4 give disjoint closed ranges (for instance use $L_{\rm next}=32 L\log L$ at large $L$). Supergradients stay locally bounded and have closed graph by concavity on $U$. Thus slightly enlarged disjoint ranges still contain all the corresponding slopes on small neighborhoods. Each neighborhood would contain a facet, necessarily distinct across the selected scales. This proves Theorem 2. It does not require the facets themselves to intersect the original fixed plane.

## 6. Why the bounds alone do not decide the question

Linearly interpolate $y\log(1/y)/4$ at the points $y=2^{-j}$, $j\ge4$, and set its value at zero to zero. This is concave, has the same two-sided estimates (1) and has a line segment in every open subarc. It is a scalar comparison example only. A proof excluding a dense covering by genuine facet patches in some open positive-coordinate region would suffice by §5.
