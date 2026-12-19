# Stability of the physical device and the forced peak profile

This proof uses the reduction of [Zhang and Cui, Sections 3–7](https://github.com/DelicateNorman/josephson-reverse-current/blob/bcbf494bc93a08ed3b2741440b914d961d1921bd/proof.md) with the modifications detailed here. Use their exact current $I$, its maximum $A$ and negative minimum $B$. All constants are for fixed $c,s>0$ and a fixed finite bound $NB\le C_0$. Consider any feasible design, rotated so a maximum of $I$ occurs at zero. Merge coincident sites, discard zero weights and use the two discrepancies $W_N,G_N$ in [stability.md](stability.md), with the original budget $N$ and actual cyclic gaps.

Set $h=\sqrt N(A+B)$, $S_N(t)=\sqrt N(I(t/\sqrt N)+B)$ and
$$T_h(t)=(h+t/\pi)_+\mathbf1_{\{t\le0\}}.$$

**Theorem.** For some $\epsilon_0>0,C_1<\infty$, uniformly over these designs for all sufficiently large $N$,
$$
 NB\ge R+\frac{h^2}4
 +\frac1{2\pi}\int_{-N^{1/4}}^{N^{1/4}}|S_N(t)-T_h(t)|dt
 +\epsilon_0(W_N^2+G_N^2)-C_1 N^{-1/24}. \tag{10}
$$

Thus for **every** asymptotically optimal sequence with $NB\to1+R$, the forward current obeys $\sqrt N A\to2$, both discrepancies vanish and the rescaled peak converges to the one-sided triangle $T_2$ in $L^1$ even on the indicated expanding windows. Indeed $h\ge2$, so every nonnegative excess vanishes, and the area difference between $T_h$ and $T_2$ tends to zero. In particular the device uses $N-o(N)$ distinct effective sites. This conclusion does not prescribe a single heavy atom or exact gap locations at finite $N$.

## Proof

Use probability measure $\mu$ of the physical design and the proposal's $J=f*\mu$ for the limiting arm $f(x)=-\cos(x/2)$ on $0<x<2\pi$, periodically extended. Let $P_N$ average translations by $X/N$ with density of $X$ given in [proof.md](proof.md). Write $F=P_N J$, $D=-\min F$ and use circle mean $\langle\cdot\rangle$. For clarity the input estimates from Sections 3–5 are
$$
 \|I-F\|_\infty=O(N^{-2}\log N),\quad
 dJ=K\,dx-2\mu,\quad K=1/\pi+O(N^{-1}),\quad
 \|J\|_\infty=O(N^{-1/2}),\quad J\ge-O(N^{-5/6}).
$$
Here $K$ is the slope in the proposal, unrelated to the pair potential. In particular $F'\le1/\pi+O(N^{-1})$ and $h$ is bounded. These bounds apply for $NB$ bounded without requiring a specified rate of convergence to optimality.

### Retaining the slack of the peak

Take $\delta=N^{-1/4}$ and $0\le\chi\le1$ as in Section 6, zero on $|x|\le\delta$ and one outside $|x|<2\delta$, with derivative $O(1/\delta)$. Put $Y=\chi(J+D)$. The uniform commutator error between $P_NY$ and $\chi(F+D)$ is $O(N^{-5/4})$, by the first absolute moment of $X$. Thus $P_NY\ge-O(N^{-5/4})$. By preservation of the mean and the approximation to $I$,
$$N\langle Y\rangle\le NB-\frac1{2\pi}\int_{-N^{1/4}}^{N^{1/4}} S_N(t)\,dt + O(N^{-1/4}).$$
We use $F+D\ge0$ on the discarded transition region. On $[-\pi h,0]$, the upper slope bound on $F$ and uniform approximation give $S_N(t)\ge h+t/\pi-O(N^{-1})$. Elsewhere $S_N\ge0$. Hence in the integral we can replace $S_N$ by $T_h+|S_N-T_h|$ at cost $O(N^{-1})$. The triangle contributes $\pi h^2/2$ in the unnormalized integral.

### Quantitative cell extraction

Write $dY=a\,dx-2\chi\mu$, $a=\chi K+\chi'(J+D)$. Take $q_*=1/\pi+C N^{-1/4}\ge a$. The positive correction $(q_*-a)dx$ has mass $O(N^{-1/4})$ by the support and slope bounds. Split into $m=\lceil N^{19/24}\rceil$ equal-mass arcs and place those masses at their right endpoints, giving $\sigma$. In the zero mass case take $\sigma=0$. The discrepancy of cumulative masses is $O(N^{-25/24})$. Hence we may take
$$dZ=q_*\,dx-2\chi\mu-\sigma,\qquad \|Z-Y\|_\infty=O(N^{-25/24}).$$
Put $M=N+m$ and $\nu=(2\chi\mu+\sigma)/(2\pi q_*)$, a probability on at most $M$ sites. The change of scale in Section 7 has loss $O(m/N)=O(N^{-5/24})$ because $s>0$ gives $\sup|u p'(u)|/p(u)<\infty$. Specifically the density at scale $M$ dominates $1-O(m/N)$ times that at $N$, by integrating its logarithmic derivative in scale. Since $Z\ge-O(N^{-5/6})$,
$$\min P_M Z\ge-O(N^{-25/24}).$$
The periodic function with constant slope $1/\pi$ and downward jumps $2\nu$ has smoothed zero-mean part $-V_M/M$ by its Fourier series. It follows that
$$N\langle Y\rangle\ge(\pi q_* N/M)\max V_M(\nu)-O(N^{-1/24})
 \ge R+\eta-O(N^{-1/24}),$$
where $\eta=\max V_M(\nu)-R$. In the last step $\max V_M(\nu)$ is bounded by the preceding inequality and $N\langle Y\rangle=O(1)$, while $\pi q_*N/M=1+O(N^{-5/24})$.

### Returning to the real sites

The total variation norm of $\mu-\nu$ is $O(N^{-1/4})$. Indeed the nonnegative removed mass $\int(1-\chi)d\mu$ is $O(N^{-1/4})$ from $2\int\chi\,d\mu+\|\sigma\|=2\pi q_*$, and the normalization costs the same order. Let $q'$ be the number of original positive sites that survive multiplication by $\chi$. Then $\#\operatorname{supp}\nu\le q'+m$, and the missing-site bound after (8) gives $N-q'\le M-\#\operatorname{supp}\nu\le C M\eta$. The symmetric difference of the two supports has cardinality at most $N-q'+m$.

For weights, use $W_N=2\sum_{i:w_i>0}(w_i-1/N)_+$ and $M\ge N$ to obtain $W_N(\mu)\le W_M(\nu)+2\|\mu-\nu\|_{\rm TV}$. For gaps in turns $\ell_i$, the padded expression is $G_N=2\sum_i(\ell_i-1/N)_+$. Splitting a gap decreases this last sum before doubling by at most $1/N$, even when the gap is long. Take the union of supports, inserting at most $m$ new sites into the original set. At threshold $1/N$ the sum on the union is at most the one for $\nu$ at threshold $1/M$, by refinement and monotonicity. Thus
$$G_N(\mu)\le G_M(\nu)+2m/N.$$
Using (9), we have $W_N(\mu)^2+G_N(\mu)^2\le C\eta+O(N^{-5/12})$. Combining the estimates proves (10).

### Local measure consequence

Use signed phase coordinates $-\pi\le x<\pi$. The measures $\sqrt N\,(x\mapsto\sqrt N x)_\#\mu$ converge vaguely along every optimal sequence to
$$ \delta_0+\frac1{2\pi}\mathbf1_{\mathbb R\setminus(-2\pi,0)}\,dt.$$
Indeed $\sqrt N(J(t/\sqrt N)+B)$ has the same local $L^1$ limit as $S_N$, since $\|F-J\|_1=O(N^{-1})$ alone would give only a bounded error on this scale, but the local variation improves it. On a fixed rescaled window enlarged by one, $|dJ|$ has mass $O(N^{-1/2})$ by integrating $dJ=Kdx-2\mu$ and using the bound on $\|J\|_\infty$. For translations $|X|\le\sqrt N$ the integral of the absolute difference in physical coordinates on the window is therefore $O(N^{-1/2}|X|/N)$. The complementary event has probability $O(N^{-1})$ and costs $O(N^{-1})$ in integrated size before weighting by this probability. Averaging and multiplying by $N$ gives $o(1)$. Taking distributional derivatives now gives the displayed limit because $T_2'=\pi^{-1}\mathbf1_{(-2\pi,0)}-2\delta_0$ and $K\to1/\pi$. Local boundedness of the rescaled positive masses extends convergence to continuous compactly supported tests. The point mass describes concentration at this scale and can include many physical contacts.
