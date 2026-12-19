# The joining lemma for a genuine exponential tail

We give details of (3) of the [main proof](proof.md). Write $H_0=H_L+H_R$ and $V=H-H_0$, with tensor identities implicit. Number the last site on the left by zero. Let $W_j$ contain the $j$ nearest sites on each side, intersected with the chain. Under (1) there are uniform $v_0,v_1$ such that
$$
             \|V\|\le v_0,\qquad
             \|V-V^{[h]}\|\le v_1 e^{-\mu h},
$$
where $V^{[h]}$ retains only crossing terms contained in $W_h$. In fact a crossing term whose leftmost site is $-k$ has diameter at least $k+1$. Summing $J e^{-\mu(k+1)}$ bounds all crossing norms. For the omitted terms sum the tails starting at $k=h$ on the left and the corresponding tail on the right. No cardinality cutoff on interactions is used.

We use [Capel, Moscolari, Teufel and Wessel, Propositions 15, 18(a) and 44](https://arxiv.org/abs/2310.09182). With $H_s=H_0+sV$, $0\le s\le1$, the real-time quantum belief propagation equation reads
$$
 \frac{d}{ds}e^{-\beta H_s}
       =-\frac{\beta}{2}\{\Phi_s(V), e^{-\beta H_s}\},\qquad
 \Phi_s(Y)=\int f_\beta(u)e^{-iuH_s}Y e^{iuH_s}\,du.
$$
The kernel is normalized and nonnegative with an exponentially small integral tail. Thus $\Phi_s$ is norm contractive and preserves Hermiticity. Solve
$$
 \partial_s E(s)=-(\beta/2)\Phi_s(V)E(s),\qquad E(0)=1 .
$$
Uniqueness of the matrix differential equation gives (3) with $E=E(1)$. Both $E(s)$ and its inverse have norm at most $e^{\beta v_0/2}$ by the integral inequality, using $\partial_s E^{-1}=(\beta/2)E^{-1}\Phi_s(V)$.

For the localization take $0<b<\mu$. Uniformly along this path
$$
  \sup_i\sum_{X\ni i}|X| e^{b\,{\rm diam}(X)}\|\Phi_{H_s}(X)\|
  \le J\sup_{k\ge0}(k+1)e^{-(\mu-b)k}<\infty,
$$
where $\Phi_{H_s}(X)$ in this display denotes the interaction term of $H_s$. We used $|X|\le1+{\rm diam}(X)$ in one dimension. Proposition 44 thus gives a commutator bound $2\|Y\|\|Q\|\,|\mathrm{supp}\,Y|\,e^{b(v |u|-R)}$ at separation $R$ with a uniform finite $v>0$, even for a unitary $Q$ on the entire remote complement. We may enlarge $v$.

Let $\mathcal P_j$ average over all unitaries on the complement of $W_j$, i.e. the normalized trace there with identity reinserted. Take $h=\lfloor j/2\rfloor$ for $j\ge2$. Apply the commutator bound to $V^{[h]}$ and these unitaries up to $|u|=(j-h)/(2v)$. For longer times use the trivial commutator bound and the exponential tail of $f_\beta$. The omitted crossing interaction costs at most $2 v_1 e^{-\mu h}$. Hence for some $a,K>0$,
$$
           \|(1-\mathcal P_j)\Phi_s(V)\|\le K e^{-aj}
$$
uniformly in $s$. The factor $2h$ from the support size is absorbed by decreasing the exponent. The first radius is covered by increasing $K$. This is the localization argument of Proposition 18(a) applied along the **full path**, with only the input of the averaging map truncated. Changing the path would need its own estimate.

Solve the same equation with generator $-(\beta/2)\mathcal P_j\Phi_s(V)$ to obtain $E_j$ at parameter one. It is supported in $W_j$. Its norm and inverse norm obey the same bounds by contractivity, so one can take $c=e^{-\beta v_0}$, $C_0=e^{\beta v_0}$. Variation of constants bounds $\|E-E_j\|$ by $(\beta/2)e^{\beta v_0/2}K e^{-aj}$, proving (3). All comparisons are for finite matrices with uniform constants. In particular no imaginary-time convergence radius at the prescribed temperature is needed.
