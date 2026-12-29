# A uniform bound from the singular to the flat orbit

All projectors here act on two qutrits. Use the Frobenius norm on the **projectors**, with no trace scaling. Let
$$
 t=(1+\sqrt{17})/4,\quad P(u)=P_-+|u\rangle\langle u|,
 \qquad u=\sum_{i=1}^3 u_i |ii\rangle,\quad \sum_i |u_i|^2=1,
$$
where $P_-$ is the antisymmetric projector. Local unitaries on the two factors are allowed afterwards. This includes every symmetric unit vector added to $P_-$ by the unitary Takagi factorization, since $U\otimes U$ preserves the antisymmetric space.

**Proposition.** If a complex rank-four orthogonal projector $P$ satisfies
$$
 \|P-P(u)\|_F\le 47/10000 ,
$$
then $I+tP$ is separable, also for every smaller nonnegative coefficient. This is a sufficient radius uniform in $u$. We do not assert optimality. In particular an entire connecting path is covered with a positive transverse thickness.

Put $p_i=|u_i|^2$. At the centre the exchange coherences are $-t/2$ while central coherences have moduli $t|u_i u_j|\le t/2$. The comparison matrix of [the pair decomposition](sign.md) is
$$
 M(p)=(1+t/2)I+t\,\mathrm{diag}(p)-\tfrac t2\mathbf1\mathbf1^T.
$$
For $\delta\in[0,1]$ the central populations decrease by $\delta$ upon subtracting $\delta I$. The directed populations $1+t/2-\delta$ still suffice for both coherences. Thus the comparison proof gives separability of $I+tP(u)-\delta I$ whenever $M(p)\succeq\delta I$. This argument only uses the pair tests and comparison positivity.

For a traceless Hermitian perturbation $E$ in dimension nine the [Gurvits–Barnum ball](https://arxiv.org/pdf/quant-ph/0204159) gives
$$
 \delta I+E\ \text{separable if }\ \|E\|_F\le3\delta/\sqrt8.
$$
Indeed its squared distance to $(9\delta/8)I$ is at most $(9\delta/8)^2$ and the zero case is immediate. Take $E=t(P-P(u))$. Consequently an available radius is $3\min(1,\lambda_{\min}(M(p)))/(\sqrt8\,t)$. At equal $p$ this recovers $3(1/t-2/3)/\sqrt8=0.12103165\ldots$ by direct substitution.

To control the vanishing end put $s_0=49/3200$. If $\max_i p_i\ge1-s_0$, the distance to the corresponding coordinate centre is at most $\sqrt{2s_0}=7/40$. The triangle inequality gives $7/40+47/10000<9/50$, so the earlier [singular orbit theorem](../face/boundary.md) applies.

Otherwise the rank-one subtraction test for $M(p)-\delta I$ reads
$$
 \sum_i \frac{t/2}{1-\delta+t(1/2+p_i)}\le1.
$$
The left side is convex in $p$. The vertices of the probability simplex cut by $p_i\le 1-s_0$ are permutations of $(1-s_0,s_0,0)$, since two additional constraints must be active. For $\delta=57/10000$ the left side is strictly below one at these vertices. Each term increases in $t$, so the rational upper bound $t<1280777/10^6$ suffices. Also $8(47t)^2<9(57)^2$. This proves the proposition. The last extension follows by mixing with the identity. See [the arithmetic](check.py).

The earlier result for the exact centres and qualitative neighbourhoods is [issue 430](https://github.com/OpenRSI-Foundation/physics-commons/issues/430). The additional conclusion is uniform quantitative control. The older radii $0.18$ at the singular end and $0.12103\ldots$ at the flat end still apply there.
