# The optimal time with a polarized product bath

Denis Titov · Independent researcher

## The result

For [PC-2715](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2715) put $u=\delta^2=L^{-\gamma}$. For any fixed positive pair strength and fixed error $0<\epsilon<1/2$, in the unitary model of the question,

$$
 \boxed{\quad t_*=\Theta(L^{\alpha-2+\gamma}) \quad}
 \qquad 2<\alpha<5/2,\quad 0<\gamma<(3-\alpha)/2.
$$

Constants may depend on the fixed parameters. The [upper bound](protocol.md) works with error tending to zero. The lower bound already holds for distinguishing the two classical inputs with the necessary bias. The proof also covers $\gamma=(3-\alpha)/2$ with $\alpha$ still strictly inside its interval.

Bo Chen's [submission 995](https://github.com/OpenRSI-Foundation/physics-commons/issues/995) supplies the interval record method, the global-purity comparison and the calibrated unitary construction. Its powers are $\alpha-2+(3-\alpha)\gamma$ and $\alpha-2+\gamma$ up to logarithms. We replace the global comparison by a [regional purity estimate](purity.md) on the actual evolution. We include the propagation argument with the resulting cutoff and give a constant-factor refinement of the upper bound. Source details are in [README](README.md).

## 1. A propagation estimate

Time is in pair-strength units. Reflect if necessary to start observable propagation at site 1. Write $D_*=L-1$. Consider single-site terms and, at dyadic scales $1\le s\le D_*$, Hermitian terms in $N_s\le 2L/s$ intervals each of diameter at most $3s$ and norm at most $g_s$ per term. Index the intervals in order of strictly increasing right endpoint within each scale. For any positive weights $w_s$ summing to one define

$$
 n_s=\left\lceil\frac{D_*w_s}{3s}\right\rceil,\qquad
 q_s=\frac{144 e^2 T s g_s}{Lw_s^2}.
$$

For unit-norm endpoint observables the commutator after time $T$ has operator norm at most
$$
 2\left(\prod_s(1+q_s^{n_s})-1\right). \tag{1}
$$

Here is the record argument of [Chen](https://github.com/bochencs/pc2715-thermal-powerlaw-qst/blob/8b8ca7d574d7f4e6e24e8d1ddc5e47ba3e525501/main.tex), following [Chen and Lucas, Appendix D](https://arxiv.org/abs/2105.09960). In an ordered commutator word, read from the starting observable outwards, mark at each scale every new strict maximum interval index, including the first. A nonzero word with nonzero final commutator must reach the other endpoint. A letter extending the union to the right has to be marked, and single-site letters cannot extend. Consequently at least one scale has at least $n_s$ marks. This uses enclosing intervals even for clipped terms.

Apply inclusion-exclusion to those record-count events. For any nonempty selection of scales, prescribe their first $n_s$ marked indices, in increasing order, and fix the interleaving. Until a scale's prescribed marks are complete, between marks the only allowed indices on it are those at most the last prescribed index already visited (none before its first mark). Other scales are unrestricted. The gap sums therefore resum to unitary conjugations by the allowed partial Hamiltonians with norm one as maps on operators. One need not discard any zero words in this resummation. The finite-dimensional ordered series is absolutely convergent, and the ordering runs backwards in physical time for Heisenberg conjugation. With $m$ marks in total, the time volume $T^m/m!$ and interleaving count $m!/\prod_s n_s!$ give an intersection bound of twice the product over selected scales of

$$
 \binom{N_s}{n_s}\frac{(2Tg_s)^{n_s}}{n_s!}
 \le \left(\frac{2 e^2 T g_s N_s}{n_s^2}\right)^{n_s}
 \le q_s^{n_s}.
$$

This proves (1). In particular set $Z_*=\sum_s(sg_s)^{1/3}$ and $w_s=(sg_s)^{1/3}/Z_*$, omitting zero scales. Then
$\sum_s q_s=144e^2 T Z_*^3/L$. If this sum is below one, (1) is bounded by $2(\exp(\sum q_s)-1)$. With no positive scales the commutator vanishes.

## 2. Clip using the true marginals

For a fixed horizon $T$ write
$$
 M=\log(2L/u)+T u^{\alpha-3/2},\qquad
 m_s=\lceil K(M+us)\rceil.
$$
Here $K$ is sufficiently large depending only on $\alpha$. Remove scalar and one-site components as in the purity proof. Group pairs of length in $[s,2s)$ by the cell of $s$ consecutive sites containing their left end. Each group lies in that cell and the next two, truncated at the chain end. Merge groups with the same enclosing right endpoint. This preserves an enclosure of at most $3s$ sites and meets the hypotheses of Section 1.

For each such sum $V$, uniformly in time,
$$
 \|V\|_{\rm op}\le C_0 s^{2-\alpha},\qquad
 \|V\|_{2m}\le C_0 m s^{1-\alpha}\quad(m\ge1).
$$
For the second bound split into nine Pauli-label sums. For fixed labels the product at any site in a contributing trace has even length, since there are at most two Pauli types at that site and the product must be scalar. Pair the $4m$ slots in at most $(4m)^{2m}$ ways and choose a site for each pair in at most $(3s)^{2m}$ ways. Each coefficient product is at most $s^{-2m\alpha}$ in absolute value. Take the root and use the triangle inequality. This does not require commutativity between overlapping bonds.

Spectrally clip each $V$ to a Hermitian term $V'$ on its own interval $I$ with norm bounded by

$$
 g_s=\min(C_0s^{2-\alpha},e C_0 m_s s^{1-\alpha}).
$$

For $E=V-V'$, $\|E\|_2\le g_s e^{-m_s}$ by the $2m_s$ moment bound in the active case, and $E=0$ otherwise. For either computational basis input let $\rho(t)$ be the **original** evolution with the given bath. By (P), increasing $K$ if necessary, throughout $0\le t\le T$
$$
 F_I(t)^{1/2}\le e^{m_s/2},\qquad
 \operatorname{Tr}\rho(t) E(t)^2
 \le F_I(t)^{1/2}\|E(t)^2\|_2
 \le C_0 g_s e^{-m_s/2}.
$$
The last step uses $\|E\|_{\rm op}\le C_0$ since $\alpha>2$. In the variation-of-constants formula for the difference of the two evolved purifications, use the original propagator up to time $t$ and the clipped one afterwards. The error in vector norm is at most the integral of the sum of these square roots. There are $O(L)$ groups. Thus for $T\le L$ this error is $o(1)$, e.g. by also taking $K\ge24$. The same clipped Hamiltonian works for both inputs. We have no need for purity control on a clipped trajectory.

## 3. Sum the velocities

Write $x=3-\alpha\in(1/2,1)$. Then
$$
 s g_s\le C_\alpha\big(\min(s^x,M s^{x-1})+u s^x\big).
$$
Sum the cube roots over dyadic scales. The first term grows geometrically up to $M$ and decreases geometrically beyond it, the second grows to scale $L$. Hence
$$
 Z_*^3\le C_\alpha(M^x+uL^x). \tag{2}
$$

Set $\beta=1-x+\gamma$ and take $T\le c L^\beta$, $0<c\le1$. This is sublinear. Then $T u L^{x-1}\le c$. For the other term of (2), $M\le C(\log L+L^{1-x+(x-1/2)\gamma})$, so $TM^x/L=o(1)$. Indeed the power margin is

$$
 1-\beta-x[1-x+(x-1/2)\gamma]
 =x^2-\gamma(1+x^2-x/2)
 \ge \tfrac{x}{2}(x-\tfrac12)(2-x)>0 .
$$

Choose $c$ small enough that (1) is less than $1-2\epsilon$ for large $L$. The two input states differ by conjugation with the input Pauli $X$. Their clipped output $Z$ expectations therefore differ by at most this commutator norm, and their true expectations by at most that plus $o(1)$. Half-diamond error at most $\epsilon$ would force a difference at least $2(1-2\epsilon)$. This proves the lower bound. Together with the [unitary implementation](protocol.md) it gives the claimed order.
