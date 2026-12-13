# 3. The large-scale leading profile for all even orders

Assume exact homogeneous incompressible increments on the entire relative space, $\kappa=0$ and a smooth compactly supported stirring covariance $\chi$. Set
$$
 Q=\int_{\mathbb R^d}\chi(y)\,dy,\qquad \varepsilon=1/R,\qquad
 U_{2j}^\varepsilon(X)=R^{j\beta}F_{2j}(RX).
$$
Here $\varepsilon$ is a ratio of lengths. For fixed shapes away from all pair collisions,
$$
 U_{2j}^\varepsilon(X)\ \longrightarrow\ Q^j W_{2j}(X). \tag{11}
$$
Convergence is smooth on compact subsets of that open set. The universal profile, homogeneous of degree $-j\beta$, is given by a recursion over genuine collision traces, below. The limit is positive for $Q>0$. For $Q=0$ this scale vanishes. [Section 4](matching.md) treats the resulting four-point problem further. A nonzero charge is allowed by the covariance convention on infinite space, since mean-zero forcing in probability does not require zero spatial spectral density at zero.

## 3.1. Green kernels and uniform estimates

Work in the relative space with Lebesgue volume. When treating a pair $i,j$ use linear coordinates $y=x_i-x_j$, $v$ the remaining centered configuration and $z$ the displacement of the pair center from the center of the remaining points. For two points only $y$ is used. In any integral with these coordinates $G_N$ denotes the positive Green kernel relative to $dy\,dv\,dz$, with the constant Jacobian included. The operator is the same geometric operator in all formulas.

Here are details supporting the kernel bounds used below. The closed energy form is Markovian by truncation. Interpolation in (4) gives
$\|f\|_2^{2+2\gamma/m}\le C E(f)\|f\|_1^{2\gamma/m}$.
The $L^2$ energy derivative for its heat semigroup, $L^1$ contraction, duality and the semigroup property then give the $L^1$ to $L^\infty$ bound $Ct^{-m/\gamma}$. Thus the heat kernel is nonnegative and the integral over time defines the Green kernel. For any bounded measurable set $K$, integrating its indicator against this kernel gives the bound
$$
 \|L^{-1}{\bf1}_K\|_\infty\le C |K|^{\gamma/m}
$$
by splitting the time integral where $1=Ct^{-m/\gamma}|K|$. On separated bounded sets the Green kernel is locally bounded even as an argument approaches a collision, by the local $L^1$ to supremum estimate in Section 1.4. In detail, first approximate a unit mass on one set by nonnegative smooth functions there. The potentials have uniformly bounded $L^1$ on bounded sets by symmetry, are form harmonic off the supports and hence bounded in local supremum and energy on the separated set by iteration and the cutoff energy estimate. Pass by local compactness. For a source point off all collisions the limit is unique by testing against a smooth function supported in the separated set, since its potential is smooth near the source by ordinary elliptic regularity. This also selects a representative at each regular source point. Scaling the homogeneous form gives
$$
 G_N(aX,aY)=a^{\gamma-m}G_N(X,Y).
$$
In particular $G_N(X,Y)\le C |Y|^{\gamma-m}$ if $|Y|\ge2|X|$ in the centered Euclidean norm, by scaling the two arguments to separated compact sets. The kernel is strictly positive between regular points off its pole: use the positive Dirichlet Green function on connected uniformly elliptic subdomains avoiding the planes and domain monotonicity. Such domains join any two regular points since the planes have codimension at least two.

We use the stationary bound of [Hakulinen, Theorem 1.1](https://arxiv.org/abs/math-ph/0210001) for smooth compact covariance and the homogeneous inertial Green hierarchy:
$$
 |F_{2j}(X)|\le C_j\sum_{\pi}\prod_{\{a,b\}\in\pi}
      (1+|x_a-x_b|)^{-\beta},\tag{12}
$$
where $\pi$ runs over pairings. To cover signed covariances dominate $|\chi|$ pointwise by a positive multiple of the autocorrelation of a nonnegative smooth bump large enough to cover its support, then use positivity in each Green integral and the theorem for the majorant. This also gives the local energy assertion used in Section 2. Indeed truncate the bounded right-hand sides in space, apply the local cutoff energy estimate with the resulting potentials bounded by the positive hierarchy, then pass to the limit by dominated convergence and weak compactness. In particular (10) applies to (9).

## 3.2. The recurrence

Take $W_0=1$. In the two-point difference coordinate
$$
 F_2(r)=\frac1{d-1}\int_r^\infty s^{-\beta-1}
                     \int_0^s t^{d-1}\chi(t)\,dt\,ds,\qquad
 W_2(r)=\frac{r^{-\beta}}{(d-1)\beta |S^{d-1}|}.
$$
This is the unique bounded-at-zero, decaying radial Green solution. In particular if $Q=0$ the entire two-point function vanishes beyond the support radius. For $N=2j\ge4$ use
$$
 W_N(X)=\sum_{i<j'}\int G_N(X;0,v,z)\, W_{N-2}(v)\,dv\,dz .\tag{13}
$$
The notation $G_N(X;0,v,z)$ means its constant term in the **single-pair** fusion (10) in the second argument at fixed distinct centers. This trace is well defined for almost every $(v,z)$ and locally smooth where the centers are distinct. It is positive there. In fact on a small ball around such a pair away from the pole the kernel is nonnegative and positive away from the collision plane. To see strict positivity of the trace one can use the following comparison.

At a pair collision let $r=|y|$ and let $Z$ denote all center coordinates relative to the target point. In a sufficiently small cylinder consider
$w=1-C|Z|^2+K r^\gamma$. The pair term is $L r^\gamma=-(d-1)\gamma d$ in the difference coordinate, with zero boundary flux at the origin. The other term has bounded second derivatives times bounded coefficients, so take $K$ a sufficiently large multiple of $C$. Choose the center radius first with $C$ large enough that $C|Z|^2\ge 3$ on that side, then the pair radius so small that $K r^\gamma<1$. Thus $L w\le0$ in the cylinder, $w<0$ on its center-variable side, and a small positive multiple of $w$ is below the kernel on the outer pair-radius side by strict elliptic positivity and compactness. Weak comparison follows by testing the positive part of the difference, using the form closure and the zero capacity of the collision. The estimate implies positivity of the constant trace by annular averaging.

In (9) the scale factors cancel exactly since $\beta+\gamma=d$. Each summand for $U_N^\varepsilon$ is
$$
 \int G_N(X;y,v,z)\,\varepsilon^{-d}\chi(y/\varepsilon)
              U_{N-2}^\varepsilon(v)\,dy\,dv\,dz .\tag{14}
$$
For fixed regular $X$ the supports in $y$ stay separated from the pole for small $\varepsilon$. At fixed generic $v,z$ the $y$ integral of the kernel with this weight tends to $QG_N(X;0,v,z)$ by (10) applied to a pair and summation over dyadic shells. Its absolute value is bounded uniformly by $C_X(1+|(v,z)|)^{\gamma-m}$ by Section 3.1 and equivalence of norms. The scaled version of (12) bounds the remaining factor by
$C\sum_{\pi}\prod_{\{a,b\}\in\pi}|v_a-v_b|^{-\beta}$.
Each product is locally integrable since the $j-1$ differences are independent coordinates and $\beta<d$. On successive dyadic shells of radius $S$ at infinity the bound after integration is
$O(S^{\gamma-m}S^{m-d-(j-1)\beta})=O(S^{-j\beta})$.
Thus dominated convergence and induction prove (11) and (13). On compact sets of distinct points the rescaled functions are eventually harmonic, with bounded local suprema, so interior elliptic estimates give the stated smooth convergence. The profile remains defined by (13) even at zero charge, by using any positive-charge covariance to establish its bounds.

## 3.3. A nonzero connected contribution

For nonzero $Q$ the four-point limit does not factor into Wick products. Indeed $W_4$ is harmonic off the diagonals by (11). The Wick sum built from $W_2$ is not. Evaluate on a common axis at coordinates $0,\delta,-1,1$ with $\delta>0$ small. For the term $W_2(x_1-x_2)W_2(x_3-x_4)$ the single-pair terms vanish. The cross derivatives give the product of the two nonzero signed radial derivatives times
$$
 (d-1)\big[1-1-(1+\delta)^\xi+(1-\delta)^\xi\big]
      =-2(d-1)\xi\delta+O(\delta^3).
$$
Its order is $\delta^{-\beta}$ with nonzero leading coefficient. The two other products and their images under $L_4$ remain bounded. Consequently the connected fourth moment has a nonzero $R^{-2\beta}$ coefficient on an open set of separated shapes. The sign of this coefficient for every shape is not asserted. A Gaussian replacement retaining exactly the leading two-point function would miss a term of leading order.

