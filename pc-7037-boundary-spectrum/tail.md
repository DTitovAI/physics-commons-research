# A local test using two distant ports

Keep the notation of [the proof](proof.md). The spectral argument uses odd lengths. Here is a separate obstruction on both parities that does not use a strength bound at radius zero.

For a positive diagonal matrix $P$ write $p_{ab}$ for the entries at configurations differing only at two specified ports, where the respective labels are $a,b\in\{0,2\}$. Put
$$
 R=\frac{p_{22}p_{00}}{p_{20}p_{02}} .
$$
For a decomposition of $\log P$ into operators $\Phi_X$ plus a scalar, even using nondiagonal terms, take the four diagonal expectations in the product basis with signs $+,+,-,-$. Every term missing either port cancels. Consequently
$$
 |\log R|\le 4\sum_{X\ni i,j}\|\Phi_X\|\le 4 f(d(i,j)),
 \qquad f(r)=\sup_{L,i}\sum_{X\ni i:\,\operatorname{diam}X\ge r}\|\Phi_X\| .
$$
The same estimate holds with opposite logarithm sign. On the two-circle cut keep the second circle fixed. Distances are along the circle or in the ambient lattice with periodic distance. No shortening between the marked sites occurs.

Place $n$ ones between the ports and fill the complementary arc with zeros, with $L\ge 2n+2$ and $n\ge1$. The separation is $n+1$. Multiplying the rank-one matrices at the ends and the reset on the complementary arc gives
$$
 R_n=\frac{(w^T M_1^n w)(v^T M_1^n v)}
 {(w^T M_1^n v)^2}
 =\frac{(a_n+2t_n)(2+2t_n)}{(3+2t_n)^2},
 \quad t_n=32^{-n},\quad
 a_n=\begin{cases}5& n\ \mathrm{even},\\4& n\ \mathrm{odd}.\end{cases}
$$
In particular the two limits are $10/9$ and $8/9$. For any fixed $r$ we can take arbitrarily large odd $n\ge r$ within either sequence of circumferences. Hence $f(r)\ge\log(9/8)/4$. On the torus this applies to both Gram logarithms by choosing their respective emitting circles, and to the density logarithm. On a single circle the receiving Gram is the identity.

## Infinite straight cut

The associated classical diagonal process has independent uniform hidden edge variables. Given those variables, outputs are independent with kernels $M_b$. Thus output sets more than one apart are independent. For a specified string $b_1,\ldots,b_k$ its cylinder probability is $4^{-k-1}v^TM_{b_1}\cdots M_{b_k}v$, positive by the same path argument. A zero at either end resets the transfer product because $M_0=vv^T/8$.

For a precise infinite-volume statement, suppose there were continuous single-site conditional probabilities on all exteriors, agreeing almost surely with this process. A zero on each side cuts off all dependence beyond these two zeros, by the cylinder formula, first on finite events and then by conditional expectation convergence. On each such exterior cylinder the version must equal the resulting constant everywhere, since every cylinder has positive probability.

Fix the left neighbor of site zero to zero. To the right specify $n$ ones, then a marker $b=0$ or $2$, then zero. For the central ratio of probabilities of 2 and 0 the two marker choices give a ratio of ratios $R_n$. Each central ratio is bounded above and away from zero uniformly in $n$ by entrywise comparison of $M_2$ with $M_0$ (between $1/2$ and $2$). The central 0 probability itself is at least $1/8$, since $\sum_b M_b=8M_0$. With identical fixed left histories the two exteriors converge to the same limiting exterior. Continuity is contradicted. In particular this process cannot be the classical Gibbs state of a uniformly absolutely summable interaction, whose local energy differences are uniform limits of cylinder functions. This last assertion concerns the diagonal process. The finite-circle mixed difference already handles general quantum interaction terms.

The high-energy witness uses rare words. Uniform small errors in their individual probabilities in an **absolute** metric need not preserve the ratio. Neither the conditional test nor the spectral argument asserts nonlocality of a truncated entanglement spectrum.
