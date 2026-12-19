# An obstruction that survives arbitrary unused modes

Take $r>d>0$ with $H(r)>a=b-2\tau\log 2$. By [the variational argument](variational.md), choose a profile $y$ and signed measure $\mu$ with the following properties. We may slightly reduce the gap, keeping it strictly larger than $d$, localize to secure a finite first moment, and decrease the cost if needed.
$$
 \mu=\sum_i p_i\sigma_i\delta_{x_i},\quad
 p_i>0,\quad \sum p_i=1,\quad\sum p_i |x_i|<\infty,\quad \sigma_i=\pm1,\qquad
 \int I(y)=c<1,\qquad
 J=\sum_i p_i G_y^\rho(x_i,\sigma_i)>a .\tag{13}
$$
Here $0<\rho<d$. All atoms are distinct and have finite individual loss. We prove that, with probability tending to one, no currents at trim $\tau+2N^{-3}$ integrate through $K_d$. The construction contains two scales of peaks. A sparse auxiliary set makes the unused band uniformly small in the local window. The atoms in (13) test it with much higher accuracy by Fourier cancellation.

## 1. Local sampling and rounding

Work relative to an integer origin $j_0$, with samples $Y_{j_0+h}$ as in [currents.md](currents.md). Keep the window $|h/\lambda|\le4\ell^2$, which does not repeat any coil. For every atom choose an integer $j_i$ nearest to $j_0+\lambda x_i$ subject to
$$
 (-1)^{j_i}\sigma_i=-1,\qquad |(j_i-j_0)/\lambda-x_i|\le1/\lambda . \tag{14}
$$
The parity ensures the adverse lower current limit for both signs. All indices are lifted to the line.

First give the independent samples in the window means equal to the averages of $y$ over their respective cells of width $1/\lambda$ centered at $h/\lambda$. Use an exponential tilt of the uniform law for each such mean $m$, with density relative to uniform equal to $\exp(vY-\Lambda(v))$, $\Lambda'(v)=m$. The mean is interior since $|y|<1$ almost everywhere. The relative entropy is $I(m)$ per cell, so the total is at most $c\lambda$ by Jensen.

Make the following two modifications to this local law.

1. Take an increasing initial segment of the atoms, eventually containing each fixed atom, of size at most $\lambda^{1/4}$ with rounded centers in $|h/\lambda|\le\ell^2$ and mutual distance at least $\sqrt\lambda$ indices. Such a slow exhaustion exists by distinctness (use the full list eventually if finite). At each of the two neighbors $j_i-h$, $h=\pm1$, replace the law by a uniform on the interval specified by $\sigma_i\operatorname{sgn}(h)Y\in[1-1/\ell,1]$. This costs at most $2\lambda^{1/4}\log(2\ell)=o(\lambda)$. Rounding to a specified parity can move a center a whole cell. This correction avoids sampling the wrong side of a jump.
2. Put $P=\lfloor\lambda/\ell\rfloor$ and $R=\lfloor\lambda/\ell^6\rfloor$. Choose an independent random grid offset uniformly modulo $2P$. At centers spaced by $P$ with this offset assign alternating signs $\sigma=\pm1$. Use all centers with $|(j-j_0)/\lambda|\le3\ell^2$. For $1\le |h|\le R$ overwrite the law at $j-h$ by a uniform with $\sigma\operatorname{sgn}(h)Y\in[1-1/\ell,1]$. These patches are disjoint and lie within the window for large $N$. There are $O(\ell^3)$ centers, and the extra cost is $O(\ell^3R\log(2\ell))=o(\lambda)$. Each cell has probability $O(\ell^{-5})$ of being overwritten. The second modification takes precedence.

Given the offset draw independently. By convexity of relative entropy the resulting mixture $Q$ has entropy relative to the original product law at most $(c+o(1))\lambda$.

## 2. Scores of this sample

The following limits hold in probability under this local law, uniformly over extensions outside the window. Write $U,e$ as in [currents.md](currents.md), and use the rounded indices (14).
$$
 \sum_i p_i U_{j_i}^{\sigma_i}\longrightarrow J,\qquad
 \lim_{\zeta\downarrow0}\limsup_N
 \mathbb E_Q\sum_i p_i\sum_{1\le |h|\le\zeta\lambda}
 e_{j_i,h}^{\sigma_i}=0 . \tag{15}
$$
For the expectation one can use a supremum over extensions. Here and below the unbounded list of indices causes no independence assumption between tests.

We supply the details. Atoms outside $|x_i|\le\ell^2$ have total mass $O(\ell^{-2})$ by the first moment, so even the crude $O(1+\ell)$ bound for absolute scores or near losses costs $o(1)$ there. For the other atoms truncate outer tails at $B\lambda$ with fixed $B>1$, at cost $O_\rho(1/B)$. All retained cells lie inside the window eventually. For fixed $\zeta>0$ out to this cutoff and away from $|h|\le\zeta\lambda$, the unmodified sums converge in expectation to the corresponding annular integrals for each fixed atom, by cell averaging, the rounding error in (14), and translation continuity in $L^1$ of the truncated kernel. The variance of each random sum is $O_{\rho,\zeta}(1/\lambda)$ by independence and the bound on the sum of squared coefficients. The averages converge in $L^1(Q)$ before modifications by the triangle inequality and dominated convergence. The neighbor modifications affect this annulus by $O_{\rho,\zeta}(\lambda^{1/4}/\lambda)$. The random patches change even the whole sum by $O(\ell^{-5}(1+\ell))$ in expected absolute value by coupling to the sample before overwriting.

For short distances the sinc correction is bounded by $C_\rho\zeta^2$ in the sum. For $|h|\ge2$ each cell of $j_i-h$ is on the intended side of $x_i$ and its distance is at most $(|h|+3/2)/\lambda$. Thus the expected unmodified defect, without the sinc correction, is at most twice the integral on that cell of
$$
 [1-\sigma_i\operatorname{sgn}(x_i-z)y(z)]/|x_i-z|.
$$
These integrals up to radius $\zeta+2/\lambda$ tend to zero in weighted sum as $\zeta\downarrow0$, by (13) and monotone convergence of the integrable defects. The terms with $|h|=1$ after the first modification cost $O(1/\ell)$ on included atoms and a bounded amount on the remaining vanishing mass. Changes due to other selected pairs cost $o(1)$ on included atoms by their mutual spacing. On a nonselected atom at most one pair can be closer than $\sqrt\lambda/3$ to its rounded center, hence all changes there cost $O(1)+O(\lambda^{1/4}/\sqrt\lambda)$ per such atom. Their total weight goes to zero. The patch coupling bound again applies. This proves the second part of (15), and together with the annular estimates, $2H_L^{\rm har}-2\ell\to2\gamma_E$ and Markov's inequality, the first.

## 3. Controlling the unused band

Assume feasibility at the relaxed trim. Apply (7) at $u=t$. The free function $f$ has frequency magnitudes below $d$, and its supremum and first derivative are bounded uniformly, independently of the window event. For a patch center $j$ of sign $\sigma$, using positivity, (8) and partial summation,
$$
 \sigma F_j(Yw)\ge 2\log R-O(1+\log(\lambda/R)).
$$
Indeed the inner part has harmonic mass $2\log R+O(1)$, factor loss $O(\log R/\ell)=O(1)$ and sinc error $O_\rho((R/\lambda)^2)$. The exterior costs at most $C_\rho(1+\log(\lambda/R))$. Consequently
$$
 \sigma f(j/\lambda)\le\tau+2N^{-3}-t(2\ell-O(\log\ell))+O(t^2)=o(1).
$$
The patch signs alternate and their spacing in the continuous coordinate tends to zero. The derivative bound now forces $\sup|f|=o(1)$ throughout $|(j-j_0)/\lambda|\le 2\ell^2$, including between nodes. This statement is deterministic for any sample meeting the patch conditions.

By the local square-mean bound after (10), on intervals of length $O(\lambda)$ inside this region the RMS deviation of currents from one is $o(1)$. Hence in (10) replacing the weights by one in the defect and tail terms at $\zeta\lambda< |h|\le B\lambda$ costs $o(1)$ for fixed $\zeta,B$, uniformly on $|x_i|\le\ell^2$. Outside that range of atoms the crude weighted error is $o(1)$. Beyond $B\lambda$ the tail costs $O_\rho(1/B)$. For the remaining short distances use (15) and bounded weights. We obtain, with errors tending to zero in $Q$-probability uniformly for every extension and every feasible current,
$$
 \sum_i p_i(\sigma_i F_{j_i}(Yw)-2\ell)
 = J -2\log2\sum_i p_i(w_{j_i}-1)+o(1). \tag{16}
$$
In particular the averaged signed field before subtracting $2\ell$ is $2\ell+O(1)$ on these events.

The exact gap now matters. For any such $f$, its finite Fourier sum and (13) imply $\sum_i p_i\sigma_i f(j_0/\lambda+x_i)=0$. Rounding costs at most $O(1/\lambda)$ by the derivative bound. This is $o(t)$, much stronger than mere local smallness. Multiply (7) by $p_i\sigma_i(-1)^{j_i}$ and sum to get
$$
 -\sum_i p_i(w_{j_i}-1)=t\sum_i p_i\sigma_i F_{j_i}(Yw)+o(t).
$$
It follows first that the left hand side is $\tau+o(1)$. Apply (16) again and use its upper bound $\tau+2N^{-3}$ on the current side to obtain
$$
 2\ell+b+o(1)\ge 2\ell+J+2\tau\log2+o(1),
$$
in contradiction to (13). More explicitly, all probabilistic errors can be bounded by a deterministic tolerance tending to zero on window events of $Q$-probability tending to one, by a diagonal choice in (15)–(16). The positive fixed margin rules out any feasible extension on these events. The event may use existence of the patch offset, since there are only $2P$ possibilities and all estimates are uniform given the patch inequalities.

## 4. One obstruction somewhere

Let $E$ be a local window event as above, using the existence convention, and $P_0$ the original product law on it. The elementary two-set entropy bound
$$
 Q(E)\log(1/P_0(E))\le {\rm KL}(Q\,\|\,P_0)+\log2
$$
follows by grouping $E$ and its complement. Thus $P_0(E)\ge\exp(-(c+o(1))\lambda)$ with $c<1$. Place disjoint windows of $O(\lambda\ell^2)$ cells in the array. Even fixing the parity of their origins leaves $\exp(\lambda-o(\lambda))$ independent placements. With probability tending to one at least one rules out every feasible extension. This proves the second implication of [the main proof](proof.md).
