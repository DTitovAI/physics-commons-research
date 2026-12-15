# A horizontal rank hierarchy for wall-to-wall heat transport

Denis Titov · Independent researcher

The [bounded-temperature theorem](bounded.md) strengthens the following upper bound for all ranks above one by retaining the physical temperature range. The two different relaxations have different sharp exponents.

## Predictions and theorems

Let $P=\mathrm{Pe}$ and $J=\mathrm{Nu}$. Consider the continuum model of [Problem 40](https://openrsi.foundation/openrsi-physics/#task-wall-transport-branching) with wall separation one, arbitrary horizontal period and no slip. **Horizontal rank at most $m$** means the vertical velocity can be written
$$
 w(x,y)=\sum_{i=1}^m f_i(x)g_i(y).
$$
The functions may depend on $P$. There is no restriction on the temperature's horizontal rank, on the number of Fourier modes of any $f_i$ or on the horizontal mean shear.

**Theorem 1.** For absolute constants, independent of $m$, period and power,
$$
 J\le C(1+P^{\gamma_m}),\qquad
 \gamma_m=\frac{2(4^m-1)}{3\cdot4^m-1}. \tag{1}
$$
One can count distinct positive horizontal wavenumbers instead of rank, even with arbitrary height-dependent phase. The first exponents are $6/11,30/47,126/191$. The upper bound also holds with more than one periodic horizontal direction.

**Theorem 2.** In the relaxation retaining the horizontally averaged heat equation, wall data and exact temperature energy identity, the maximum in the sense of a supremum lies between $cP^{\gamma_m}$ and $C P^{\gamma_m}$ for all large $P$, uniformly for every integer $m\ge1$. For the lower bound the two-dimensional horizontal period can be fixed to one. The relaxation permits arbitrary real temperature fields satisfying precisely the constraints below, without an additional range constraint. The construction does not solve the unaveraged heat equation.

**Consequence.** In actual flows attaining $J\ge c P^{2/3}/(\log P)^b$ for fixed $c>0,b\ge0$, horizontal rank must be at least
$$
 \log_4\log P-\log_4(1+\log\log P)-O_{b,c}(1).
$$
For $b=0$ the second subtraction can be dropped. This follows from $2/3-\gamma_m=4/[3(3\cdot4^m-1)]$. These are necessary conditions, without an assertion that a particular geometry of branching is necessary.

[Finite-power restrictions](bands.md) give explicit tests at both powers of Problem 40, including the intervals $42<k<150$ and $121<k<313$ for a single effective wavenumber to attain the respective comparison currents. These tests do not establish a new feasible current.

## 1. Two identities and a spectral test

Use normalized volume averages and horizontal averages denoted by a bar. In the steady problem $\nabla\cdot u=0$, $u=0$ at the plates, $\|\nabla u\|_2\le P$, and $u\cdot\nabla T=\Delta T$ with wall values one at $y=0$ and zero at $y=1$. Averaging the equation and multiplying it by $T$ then integrating give
$$
 J=-\bar T'(y)+\overline{wT}(y)\quad\text{a.e.},\qquad \|\nabla T\|_2^2=J. \tag{2}
$$
The boundary terms in the second calculation equal the current at the bottom. We only use (2), wall values and the velocity constraints in the upper bound. They define the relaxation in Theorem 2. By integration and Cauchy-Schwarz $J\ge1$.

Let $\mathcal D=\sqrt{-\Delta_x}$ on horizontal mean-zero functions, $\psi=\mathcal D^{-1}w$. The horizontal mean of $w$ vanishes by incompressibility. No slip gives $\psi=\psi_y=0$ at the walls. By Fourier decomposition
$$
 \|\psi_{yy}\|_2^2+2\|\mathcal D\psi_y\|_2^2+\|\mathcal D^2\psi\|_2^2\le P^2. \tag{3}
$$
Indeed the component of the horizontal velocity along a nonzero wavevector has magnitude $|\partial_y\hat w|/|k|$. The other components can only increase the cost. Smooth fields suffice for the calculation, and the estimates extend to finite-energy fields by the one-dimensional trace and Fourier identities.

Take the minimal horizontal span of $\psi$ of dimension at most $m$ and choose an orthonormal basis diagonalizing $\langle\mathcal D^2 f,\mathcal D^2 g\rangle_x$ on it. Its eigenvalues are $k_i^4$, $k_i>0$. For finite rank the span has a basis of horizontal $H^2$ functions by (3), for example from vertical projections. Only the distinct $k_i$ count. Alternatively use a containing span of the relevant Fourier eigenspaces with both phases. Then the $k_i$ are the actual frequencies.

For every $t\ge1$ we claim
$$
 J\le t+P^2\max_i\min\left(\frac{k_i^2}{1728\,t^4},\frac{t^2}{k_i^4}\right). \tag{4}
$$
When $w=0$ use $J=1$. Set $\delta=1/(2t)$ and test the first identity in (2) with density $t$ on the two wall intervals of width $\delta$. Split $\psi$ into low and high components by taking for each index the smaller of the two bounds in (4). This is a frequency split since one expression increases and the other decreases. Write $K$ for the largest low $k_i$, $k_0$ for the smallest high $k_i$ and omit an empty part.

The contribution of the mean derivative is bounded by $\sqrt t\|\bar T'\|_2$. Put $\theta=T-\bar T$. For any $f$ in the low span, $\|\mathcal D f\|_x^2\le\|f\|_x\|\mathcal D^2 f\|_x\le K^2\|f\|_x^2$. At distance $s$ from a wall, the two zero traces give
$$
 \|w_{\rm lo}(s)\|_x\le K s^{3/2}\|\psi_{{\rm lo},yy}\|_{\rm layer}/\sqrt3,
 \qquad \|\theta(s)\|_x\le s^{1/2}\|\theta_y\|_{\rm layer}.
$$
Layer norms integrate without dividing by layer width. Integrating the product with weight $t$ and summing both sides by Cauchy-Schwarz bounds the low contribution by
$$
 \frac{K}{24\sqrt3\,t^2}\|\psi_{{\rm lo},yy}\|_2\|\theta_y\|_2.
$$
For the high contribution move $\mathcal D$ onto $\theta$ to get the bound
$$
 \frac{t}{k_0^2}\|\mathcal D^2\psi_{\rm hi}\|_2\|\mathcal D\theta\|_2.
$$
These three terms use disjoint squared temperature costs whose sum is $J$. The squared velocity costs sum to at most $P^2$ by (3) and orthogonality for both forms. A final Cauchy-Schwarz and division by $\sqrt J$ give (4). Projection onto the horizontal span need not commute with $\mathcal D$.

## 2. The covering argument

Suppose $J>2$ and set $S=P\sqrt{2/J}$. At every $t\in[1,J/2]$, (4) requires some $k$ for which
$$
 k^2/S\le t\le \sqrt{kS/(24\sqrt3)}.
$$
Start with covered endpoint $T_0=1$ and extend it using any interval meeting that endpoint and increasing it, taking the farthest endpoint when needed. A finite family covering the segment allows this until $J/2$ is reached, in at most $m$ steps. Each extension satisfies $k\le\sqrt{ST_{i-1}}$, hence
$$
 T_i\le S^{3/4}T_{i-1}^{1/4}.
$$
In particular $S>1$ and $J/2\le S^{\alpha_m}$ with $\alpha_m=1-4^{-m}$. This gives $J\le 2P^{2\alpha_m/(2+\alpha_m)}$ and proves (1).

## 3. Matching construction for the relaxation

We show sharpness with constants uniform in the rank. Work in two dimensions with horizontal period one. For a chosen $m,P$ set
$$
 S=P^{2/(2+\alpha_m)},\quad
 l=\min(m,\lceil\log_4\log S\rceil),\quad
 S_i=16^{i-l} S,\quad t_0=1,\quad
 t_i=(S_i^3 t_{i-1})^{1/4}\quad(1\le i\le l).
$$
For large $P$, $S_1\ge S/(\log S)^2\ge16$. Inductively $t_i\le S_i$ and $t_i/t_{i-1}\ge8$. Also
$$
 \sum_i S_i\le16S/15,\quad
 t_l\ge16^{-1/3} S^{\alpha_l}\ge16^{-1/3}e^{-1} S^{\alpha_m}.
$$
Indeed the exponent lost to the geometric allocation is bounded by $\sum_{j\ge0}3j/4^{j+1}=1/3$. When the rank is truncated, $4^{-l}\log S\le1$.

Write $d_i=1/t_i$. Choose distinct frequencies $k_i$ by rounding $\sqrt{S_i t_{i-1}}$ up to the next multiple of $2\pi$, where equality is allowed. This changes the size by at most a factor two for large $P$, and the unrounded frequencies grow by at least $\sqrt{128}$. Thus
$$
 1/(k_i d_i^2)+ k_i^2 d_{i-1}\le 5 S_i. \tag{5}
$$

Use smooth functions $b_i(y)$ forming a quadratic partition from the interior toward the walls. In wall distance $s=\min(y,1-y)$, mode 1 starts at value one in the interior. Switch from mode $i$ to $i+1$ on $[d_i,2d_i]$ as $s$ decreases, by a fixed smooth cosine and sine rotation with flat ends. Cut the final mode to zero on $[d_l,2d_l]$. The switches are disjoint. On the support, $d_i\le s\le 2d_{i-1}$, $|\partial_y^j b_i|\le C_j s^{-j}$ for $j=0,1,2$, and $\sum b_i^2=1$ except inside the two final layers where it lies in $[0,1]$.

Let $g_i(s)=g(k_i s)$ with a smooth positive $g(z)$ equal to $\sqrt z$ for $0<z\le1/2$, one for $z\ge1$, smoothly interpolated in between. Construct a trial vertical velocity and scalar
$$
 w_0=\sqrt2\sum_i b_i g_i\cos(k_i x),\qquad
 \eta_0=\sqrt2\sum_i b_i g_i^{-1}\cos(k_i x).
$$
Extend by zero near the walls. Complete $w_0$ to $u_0$ by horizontal velocity $-\sqrt2\sum_i(b_i g_i)'\sin(k_i x)/k_i$. These fields are smooth also at mid-height because the active profiles there are constant. No slip and incompressibility hold.

At each mode, set $F=b_i g_i$, $G=b_i/g_i$. The sum of the two gradient costs has density
$$
 |F''|^2/k_i^2+2|F'|^2+k_i^2 F^2+|G'|^2+k_i^2G^2.
$$
For $k_i s\le1$ this is at most $C/(k_i s^3)$ by the derivative bounds and $g_i\asymp\sqrt{k_i s}$. For $k_i s\ge1$ it is at most $C k_i^2$. Integrating, using (5), and summing by orthogonality gives
$$
 \|\nabla u_0\|_2^2+\|\nabla\eta_0\|_2^2\le C S.
$$
The product $f=\overline{w_0\eta_0}=\sum b_i^2$ has mean $p\ge1-4d_l$ and variance $V\le4d_l$.

Scale $u=\lambda u_0$ to cost $P^2$ and $\eta=\eta_0/\lambda$. Then $L=\|\nabla\eta\|_2^2\le C S^2/P^2=C S^{-\alpha_m}$ and the product is unchanged. Define
$$
 c_0=p/(L+V),\qquad
 T=1-y+c_0\eta+c_0\int_0^y(f(s)-p)\,ds.
$$
Both wall values hold. The horizontal current average in (2) is $1+c_0 p$ and the total gradient cost is $1+c_0^2(L+V)$, the same number. Therefore $J\ge c S^{\alpha_m}=c P^{\gamma_m}$. This proves Theorem 2.

The construction aligns the mean current at each depth. In the full problem, oscillating parts of $u\cdot\nabla T-\Delta T$ must also vanish. Their control is the missing step. No lower bound for actual flows follows from this relaxation alone.
