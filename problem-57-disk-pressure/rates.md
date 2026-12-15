# Finite-size brackets and quantitative remainders

Use [the pressure proof](pressure.md) and its notation. Here we bound the error of the pinned-volume approximation, give a rate for the pressure law and state a canonical consequence. None of the exponents in the error terms is claimed optimal.

## 1. Explicit approximation of the entropy constant

For $k\ge2$ set $\beta=1-(1-1/k)^2$. Then
$$
 \begin{split}
 s_k+2(1-\beta)\log(1-1/k)+\beta\log(\pi/(16k^2))
 &\le s_\triangle\\
 &\le s_k+\beta\big(2\log(e/\beta)-\log a\big).
 \end{split} \tag{14}
$$
In particular $|s_k-s_\triangle|\le C(\log k)/k$. The lower bound is the fixed-$k$ construction in Section 3 of the pressure proof and (1) there. The upper bound needs care because, even in a pinned rhombus of side $M$, individual displacements may grow with $M$.

Take uniform displacements on $\mathcal P_M(\mathbf1)$ and keep $k$ fixed as $M\to\infty$. Use the same six rotations and $k^2$ offset classes as in Section 6 there. Only use tiles wholly in the **open** large rhombus. Write $r_\sigma$ for the number of interior variables of the large rhombus outside tile interiors, counting vector sites. Then
$$
 B_\sigma=M^2/k^2+O_k(M),\qquad r_\sigma/M^2\to\beta
$$
by the strip count. The conditioning argument (11) applies with $b_e=1+d\cdot(\phi_{q+d}-\phi_q)$ almost surely positive. Boundary-to-boundary edges have slack one, and all equalities involving a free variable occur in null hyperplanes. One can add a common positive $\delta$ to the slacks before Jensen and let it decrease to zero afterwards. In each of the three edge directions, longitudinal differences telescope on each full line since endpoints on the outer boundary are pinned. Thus the total slack is precisely the number of unoriented edges, $3M^2+2M$. As the total tile count is $6M^2+O_k(M)$, each averaged reference-edge slack is at most $1+O_k(1/M)$ by the same multiplicity-two bound. The averaged fiber term divided by $M^2$ is consequently at most $s_k+o_M(1)$.

For the marginal term, project the $r=r_\sigma$ conditioned sites onto $e_1$ and $e_2$. The Jacobian is $a^r$. On every line parallel to $e_1$, take these sites in order, beginning with the pinned outer endpoint. Replace each projected value by its difference from the preceding selected projection plus the number of unit steps between the two sites. This triangular change has determinant one. Each new variable is a sum of nonnegative slacks. On a line their sum is bounded by $M$, since including the last interval up to the far pinned end would give exactly $M$. Thus these $r$ variables lie in the nonnegative simplex of sum at most $M^2$. Use lines parallel to $e_2$ for the other projections, independently. The entropy of the marginal is bounded by
$$
 \log\left[a^{-r}\left(\frac{(M^2)^r}{r!}\right)^2\right]
 \le r\left(2\log(e M^2/r)-\log a\right).
$$
For $r=0$ use zero. This estimate does not require any connectedness of the set of pins. Divide by $M^2$, average and pass to the limit. This gives (14).

## 2. Quantitative choice of scales

For this estimate alone use the following parameters in Sections 3–7 of the pressure proof:
$$
 k=\lceil u^{1/12}\rceil,\quad K=k^2,\quad
 \tau=u^{-5/9},\quad\lambda_u=u^{-1/12},\quad L\ge u^3.
$$
All estimates are for sufficiently large $u$ with the thermodynamic limit still taken first. In the lower construction the row bounds give physical displacements $O(k/u)=o(1)$, so all non-neighbour exclusions and the disjoint label boxes remain valid. The cost of the fraction of boundary sites and shrinking factor is $O((\log k)/k)$. Expansion of the dilated density contributes an additional $O((\log u)/u)$ after extracting the constant $-2$.

In the upper bound the following estimates replace qualitative errors.

* The discarded square fraction is $O(K^2 \log u/(u\tau)+K/L)=O(u^{-1/9}\log u)$. The relative errors from the frame rims and tile count add $O(1/K+k/K+1/k)$. Hence the discarded site fraction and the relative tile-count error are $O(u^{-1/12})$, since $u^{-1/9}\log u=O(u^{-1/12})$.
* The log frame count per particle is $O(K^{-2}\log u)$. The unlabelled factor, lost scaling factors and marginal entropy each cost $O(u^{-1/12}\log u)$ per particle by the factorial estimate and (10)–(11).
* Frame position error is $O(K\tau)=o(1)$. The projected error in the lower slack test is $O(u\tau^2)=O(u^{-1/9})=o(\lambda_u)$. The relative error in (8) is $O(\tau)$.
* By (9)–(10) we may use $\epsilon_u=C u^{-1/12}\log u$ in (12), because $\alpha\le10\log u$. The logarithm being multiplied by the tile-count error is uniformly $O(\log u)$ in magnitude. The correction $O((\log u)^2/u)$ from the density factor in Section 7 is smaller than the other errors.

Consequently (14) and the two partition bounds give
$$
 a\,p(e^u)=u-2\log u+s_\triangle-2+O(u^{-1/12}\log u). \tag{15}
$$
In the last two subgradient inequalities of the pressure proof use $d=u^{-1/24}\sqrt{\log u}$. The remainder after division by $d$ is $O(d)$, as is the ordinary error in the logarithmic difference quotients. Both occurrences of $2+o(1)$ in (2) there can therefore be replaced by $2+O(u^{-1/24}\sqrt{\log u})$.

## 3. Canonical entropy with no differentiability assumption

Write $Q_{L,n}^\xi$ for the coefficient of $z^n$ in $Z_L^\xi(z)$. Let $n,L\to\infty$ along any sequence with $L^2/(an)\to1+\delta$ at a fixed small $\delta>0$. Then both liminf and limsup of $n^{-1}\log Q_{L,n}^\xi$ are
$$
 2\log(\delta/2)+s_\triangle+O(\delta^{1/12}\log(1/\delta))
 \quad\text{as }\delta\downarrow0 . \tag{16}
$$
The bounds are uniform in the exterior. For the upper bound use $z^n Q_{L,n}^\xi\le Z_L^{\rm free}(z)$ at $u=2/\delta$ and apply (15) to $(1+\delta)a p(e^u)-u$. For the lower bound take $k=\lceil\delta^{-1/12}\rceil$, $h=(1-1/k)\delta/2$ and spacing $1+h$. Since $(1+h)^2<1+\delta$ for small $\delta$, complete tiles in the trimmed square supply more than $n$ sites. Assign the sites in half-open $k$-by-$k$ tiles and take $\lfloor n/k^2\rfloor$ complete such tiles plus a subset of one more. Use the displacements of Section 3 with scale $h$ in place of $1/u$. On the last partial tile use small boundary disks at every site. A bond crossing a tile boundary from an interior vertex has its opposite endpoint on a pinned row or column. The same projection margin works, or equivalently take the missing boundary displacement to be zero when defining each full tile's pinned polytope. Non-neighbours are safe because $kh\to0$. The last partial tile has negligible effect at fixed $\delta$ as $L\to\infty$. The log contribution per site is at least $2\log h$ plus the lower expression in (14), up to vanishing thermodynamic errors. This gives (16).
