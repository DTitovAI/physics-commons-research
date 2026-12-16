# The spin-only estimate at a frozen field

All locality in this file is on the **periodic** spin torus. No bath eigenvalue enters the estimate.

## 1. Local code properties

Fix a sign $\sigma$ and set $S_i=\sigma W_i$, $n_i=(I-S_i)/2$, $M=\sum_i n_i$. Denote the $M=0$ projector by $P$. For a set $D'$ of plaquettes write $P_{D'}=\prod_{i\in D'}(I-n_i)$, $Q_{D'}=I-P_{D'}$. We use the following facts.

1. $P$ has rank four. All allowed syndromes (lists of violated checks) have this rank. Any Pauli of weight less than $L$ compresses to a scalar on $P$.
2. For an operator $O$ on a lattice ball of radius $r\le c_*L$ with $c_*$ sufficiently small, a box $D'$ of checks of radius $C(r+1)$ around it satisfies
$$
 P_{D'} O P_{D'}=\operatorname{tr}(P O)P_{D'}/4.                    \tag{9}
$$
In particular the operator norms $\|O P_{D'}\|$ and $\|O P\|$ agree by applying (9) to $O^\dagger O$.

Indeed use single-site Clifford changes, one on each parity of vertex, sending the ordered axes present at even and odd check colors to $X$ and $Z$ respectively with positive signs. Even squares become all $X$ and odd ones all $Z$. Draw a vertex at each even square center and an edge through each original site joining the two adjacent even centers. The odd centers are faces of this graph. This gives the toric code with stars and faces. Products of all checks of each color are identity and these are the only two relations, by connectedness of graph and dual. Each color count $L^2/2$ is even so either common sign is possible. The stabilizer trace gives rank $2^{N-(N-2)}=4$ for each consistent syndrome. A commuting Pauli is specified by cycles on the two graphs. A noncontractible cycle has at least $L$ edges since each step changes either covering coordinate by at most one. Contractible cycles are products of checks, with scalar signs on the chosen code. A Pauli in a small ball either violates a nearby check or its cycles fill within a slightly enlarged box lifted to the plane. Expanding in Paulis proves (9), including for boxes crossing the seam.

## 2. Uniform normal form

Use the term *rapid* for bounds by $C_p(1+r)^{-p}$ for every fixed $p$. A rapid family centered at $i$ is a sum over integer radii $r\ge0$ of operators on balls of radius $C(r+1)$ about $i$, with these bounds on the norms. Strength $\gamma$ means the bounds include the factor $\gamma$. We use periodic balls and may truncate by putting the entire final remainder at a radius of order $L$.

Fix $0<k_0\le k_i\le k_1$ independent of size and consider
$$
 H_c=-\sum_i k_i S_i,\qquad K=H_c+\sum_i V_i,\qquad
 V_i=V_i^\dagger,\quad \|V_i\|\le\gamma
$$
with uniformly bounded support radius about $i$. For sufficiently small fixed $\gamma$ the bottom four spin levels remain separated from the rest by a fixed gap along $K_\tau=H_c+\tau\sum_i V_i$. There is a unitary $U$ from $P$ to the four-level projection at $\tau=1$ such that, writing $\mu=\operatorname{tr}(P U^\dagger K U)/4$,
$$
 U^\dagger K U-\mu I
 =2\sum_i k_i n_i+\sum_{i,r} D_{ir}+D_{\rm rem}.                    \tag{10}
$$
The $D_{ir}$ are rapid of strength $C\gamma$ and
$$
 D_{ir}=Q_{ir}D_{ir}Q_{ir},\qquad
 Q_{ir}=I-P_{D'(i,r)},\qquad
 \|D_{\rm rem}\|\le C_p\gamma L^{-p}\quad\text{for every }p ,
$$
where $D'(i,r)$ lies within radius $C(r+1)$. For a fixed-radius $O_i$, $U^\dagger O_i U-O_i$ is rapid of strength $C\gamma\|O_i\|$. All constants are uniform over the interval of weights and in the site pattern. In particular
$$
 \left|\sum_{i,r}\langle f,D_{ir} f\rangle\right|
   \le C\gamma\langle f,M f\rangle                                  \tag{11}
$$
since $Q_{ir}\le\sum_{j\in D'(i,r)} n_j$ and only $O((1+r)^2)$ centers can include a given check.

### Proof of (10)

This uses the local block-diagonalization argument of [Bravyi and Hastings, especially Lemmas 3, 6 and 7](https://arxiv.org/abs/1001.4363). We give details because the coefficients of the checks here are nonuniform and the relative form is needed later.

Work on an initial interval on which the gap between levels four and five is at least $k_0$. At zero it is at least $2k_0$. Use spectral flow with a fixed filter for a smaller gap, as in [Bachmann et al.](https://arxiv.org/abs/1102.0842) or [Nachtergaele, Sims and Young, Theorems 6.3 and 6.4](https://arxiv.org/abs/1810.02428). Equivalently use the cross-band matrix element formula for the derivative of a spectral projection, with a smooth frequency filter equal to the inverse frequency times the appropriate imaginary factor outside $(-k_0/2,k_0/2)$ and regularized inside. It transports the projection irrespective of internal level crossings. The generator is a sum of time integrals of the translates of $V_i$ by $K_\tau$ with a filter having every absolute time moment finite, and has rapid strength $C\gamma$ per center.

Here are details of the uniform locality used in this argument. For finite-range $K_\tau$ the Lieb–Robinson bound and normalized partial trace onto an enlarged ball give error at most $C|X|\|O_X\|\exp[-c(r-v|t|)]$ for enlargement by $r$ (reducing the decay exponent if needed), also on tori. Split time integrals at $r/(2v)$ and telescope successive partial traces. For evolution through $0\le\tau\le1$ with a rapid interaction, use the Lieb–Robinson bound with $(1+\mathrm{dist})^{-p}$ at arbitrarily large fixed $p$. The convolution constants are uniform by polynomial ball growth. Thus conjugations by the flow in both directions preserve rapid tails. Integrating the commutator of a fixed local operator with the flow generator retains a factor $\gamma$ in the difference from the original. In these uses radius sums and overlap counts cost fixed polynomial factors, absorbed by starting with larger $p$. For example, when two families overlap at radii $r,s$ with one fixed center, only $C(1+r+s)^2$ second centers are possible, and the product lies in a ball of radius $C'(1+r+s)$. This justifies the commutator estimates below.

Fix $\tau$ in the interval and abbreviate $T=U_\tau^\dagger K_\tau U_\tau$. Write $T_i=U_\tau^\dagger(-k_i S_i+\tau V_i)U_\tau$. Then $T_i+k_iS_i$ is rapid of strength $C\gamma$. Take a real even Schwartz filter $f$ whose Fourier transform is one at zero and supported in $(-k_0/2,k_0/2)$. Set
$$
 B_i=\int f(t)e^{itT}T_i e^{-itT}\,dt + k_i S_i.
$$
Every $B_i$ commutes with $P$ by the spectral separation, and $\sum_i B_i=T-H_c$. Also $B_i$ is rapid of strength $C\gamma$. To see the small factor, filter $T_i+k_iS_i$ separately. The residual difference for the bare term is a time integral of the evolution of $[T,k_iS_i]=[T-H_c,k_iS_i]$, itself rapid of strength $C\gamma$. The extra time integral costs one additional filter moment. For locality under $T$, first conjugate by $U_\tau$, use the finite-range dynamics of $K_\tau$, and conjugate back. Thus arbitrarily long times in the filter do not require an exponential time moment. More explicitly, for a radius budget $r$, spend a fixed fraction on each conjugation and the initial support tail, and a fixed fraction on propagation for $|t|\le c r$. All remaining times are controlled by the filter tail.

Center $B_i$ by subtracting $\operatorname{tr}(PB_i)I/4$ to get $B'_i$. By (9) and truncating at $c_*L$, $\|B'_i P\|\le C_p\gamma L^{-p}$, using commutation with $P$. For local truncations $B'_i(r)$ up to that radius, (9) gives
$$
 \|B'_i(r)P_{D'(i,r)}\|=\|B'_i(r)P\|\le C_p\gamma(1+r)^{-p}.
$$
Consequently $Q_{ir} B'_i(r) Q_{ir}$ approximates $B'_i$ to that same order. Telescope these approximants over nested boxes. The increments are supported locally, are rapid, and kill the no-defect subspace in the larger box from either side. Summing the final remainders over $N$ centers preserves rapid decay in $L$. This proves (10) on the initial interval.

The relative form (11) and min-max now give a gap of at least $2k_0-C\gamma-O(\gamma L^{-\infty})$ above the first four levels. With a sufficiently small choice of $\gamma$, the first time the gap falls to $k_0$ is therefore impossible. All estimates apply to $\tau=1$. The argument uses only the spin torus, including when the chosen weights depend on $L$.
