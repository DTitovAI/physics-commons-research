# Point charges and the critical one-centre condition

## 5. From the indirect estimate to stability

Use [the kinetic bounds](proof.md) and the [electron estimate](fluctuations.md). The remaining electrostatic expression is
$$
 W=\tfrac12 D(\rho,\rho)-\sum_a Z_a\int \frac{\rho(x)}{|x-R_a|}\,dx
       +\sum_{a<b}\frac{Z_aZ_b}{|R_a-R_b|}.
$$
We claim
$$
 W\ge -C Z T - C Z^{2/3}\int\rho^{4/3}. \tag{9}
$$
For fixed electron state and positions this expression is affine in each charge separately. By independent rounding to $0$ or $Z$ with unchanged means, it suffices to prove the bound for equal nonzero charges $Z$, discarding the others. Zero nuclei is trivial. For just one, apply (5) to $\sqrt{\rho}$ and $1/|x-R_1|$ on increasing cubes and use (2).

With at least two nuclei let $d_a=\min_{b\ne a}|R_a-R_b|$. Replace each nucleus by a spherical shell of radius $8d_a$, uniform of mass $Z$. Its potential is $Z/\max(8d_a,|x-R_a|)$ by Newton's theorem. Averaging twice never increases a nuclear pair energy: the potential of one shell is bounded by that of its centre charge, whose average over the second shell is again bounded by the centre value. For each directed nearest pair the saving is at least $7 Z^2/(8d_a)$, since the first shell potential nowhere exceeds $Z/(8d_a)$. Count each pair at most twice. The shell self cost with factor one half is $Z^2/(16d_a)$. Positivity of the direct Coulomb form of the difference between the electron and shell measures now gives
$$
 W\ge \frac38 Z^2\sum_a d_a^{-1}
       - Z\sum_a \int_{|x-R_a|<8d_a}\frac{\rho(x)}{|x-R_a|}\,dx. \tag{10}
$$
Positivity follows for instance by integrating the squared potential gradient, or by approximation and the positive Fourier multiplier. All shell self-integrals are finite.

For the inner singularities take disjoint cubes $Q_a$ of side $d_a/4$ centred at $R_a$ (each fits in the ball of radius $d_a/4$). By (5) and (2) the cost inside these cubes is at most
$$
 C Z T + C Z\sum_a d_a^{-1}\int_{Q_a}\rho.
$$
For the outer remainders the inverse distance is at most $8/d_a$. Thus the total cost is at most $C Z T+C Z\int\rho V$, where $V=\sum_a d_a^{-1}1_{\{|x-R_a|\le8d_a\}}$. For $2^j\le d_a<2^{j+1}$ at most a fixed number of such balls can contain any point, by separation of their centres. Summing a geometric series starting at the smallest present scale yields $V^4\le C\sum_a d_a^{-4}1_{\{|x-R_a|\le8d_a\}}$, whence $\int V^4\le C\sum_a d_a^{-1}$. Young's inequality bounds $C Z\int\rho V$ by
$$
 \tfrac14 Z^2\sum_a d_a^{-1}+ C' Z^{2/3}\int\rho^{4/3}.
$$
This proves (9). The argument permits overlapping shells and imposes no separation hypothesis on the original data beyond distinctness.

Combining (1), (2) and (9) gives
$$
 T+\alpha\langle V_C\rangle
 \ge [1-C_1\alpha Z-C_2(q\alpha^3 Z^2)^{1/3}-C_3(q\alpha^4)^{1/4}]T. \tag{11}
$$
All estimates are quadratic-form estimates. In particular singular one-centre terms are finite for finite $T$ by (5) and (2). First take a fixed $b>0$ so small that $C_1 b\le1/3$. For $\alpha Z\le b$ the conclusion follows by making the other two dimensionless parameters small enough. For $b<\alpha Z\le2/\pi$ one has
$$
 q\alpha=(q\alpha^3 Z^2)/(\alpha Z)^2\le c/b^2.
$$
Take also $c\le b^2/66.5$ and use [Frank–Lieb–Seiringer, Theorem 2.1](https://arxiv.org/pdf/math-ph/0610062) at zero mass. This step retains the critical one-centre endpoint which (11) alone cannot give.
