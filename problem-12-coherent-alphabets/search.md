# Consequence for searches in the BB84 symmetric subspace

Fix a channel parameter $q$ in the closed BB interval of [the main proof](proof.md). For each length $N$ allow a new list of qubit rays $z_i$ and arbitrary logical states supported on the span of the spin coherent vectors $z_i^{\otimes N}$. A state with $I_c>0$ must use at least two distinct rays. The following gives a **necessary** proximity condition on any spanning list for that state.

Write $v_{ij}=1-|\langle z_i,z_j\rangle|^2$ and $v_{\min}=\min_{i\ne j}v_{ij}$ after deleting duplicates. With $b=(1-2q)^2$ let
$$
 \zeta(q)=\min\left(1-2b+\frac{4(1-b)}{5(1+b)},\frac1{5000}\right).
$$
This is zero at the left endpoint and positive above it. Let
$$
 L(N)=\log\left(384\cdot9^8(N+1)^7(5+N\log10)\right).
$$
If $I_c>0$ then at least one of the following holds:
$$
 N v_{\min}<200\log(8N),\qquad
 \frac N{25}\max\left\{\zeta(q)v_{\min},\frac{v_{\min}^2}{5000}\right\}\le L(N). \tag{12}
$$
In particular, **strictly above the left endpoint**, the closest pair has ray angle $\arccos|\langle z_i,z_j\rangle|=O_q(\sqrt{\log N/N})$. **At the endpoint** the corresponding bound is $O((\log N/N)^{1/4})$. These are asymptotic statements. The large sufficient constants can give vacuous finite restrictions. The rays are input letters, not the $N$-qubit vectors themselves. The result does not imply that a dense list works, nor does it rule out an arbitrary symmetric input, whose representation may need many closely spaced rays.

## Proof

Select a linearly independent sublist spanning the same space. Its size $m$ is at most $N+1$, the dimension of the symmetric subspace (one vector per Hamming weight). Its minimum separation can only increase. Drop inactive terms in the purification as well. In (2) one can take
$$
 \Gamma_{ij}=\frac N{25}\max\{\zeta(q)v_{ij},v_{ij}^2/5000\}
$$
using the full [one-letter bound (P1)](https://github.com/DTitovAI/physics-commons-research/blob/b959218bede88915edb11c3defb2879c46493d40/problem-12-coherent-repetition/petz.md). To improve the other part of (2), diagonalize the receiver outputs in product eigenbases. For any fixed pair the tilted classical law is a product of $N$ identical laws on at most four ordered eigenvector pairs. The priors affect the constant part of the log likelihood, without changing this product form.

For probabilities $t_a>0$ on $r\le4$ outcomes, a most probable multinomial count vector $n_a$ has probability at least $(N+1)^{-3}$. Moving one count from $a$ to $b$ gives $n_a t_b\le(n_b+1)t_a$ by maximality, also valid trivially when $a=b$ or $n_a=0$. Hence $n_a\le(N+r)t_a$ and $\sum_a|n_a-N t_a|\le2r\le8$. Terms of probability zero can be discarded because the two receiver spectra have full rank and zero basis overlap removes a term from both arrays.

Each nonconstant log likelihood contribution has modulus at most $\log9$ by the one-qubit eigenvalue floor. The entire modal type therefore has log likelihood within $8\log9$ of the mean. Using the sign of the mean at endpoints exactly as in section 1 of the main proof yields
$$
 e_{ij}(P)\ge\frac{w_{ij}}{2\cdot9^8(N+1)^3}.
$$
Replace (6) by $\bar I_S\ge d_{ij}^2 w_{ij}/(8\cdot9^8(N+1)^3)$. Together with (4) and (7), the resulting sufficient exclusion conditions are
$$
 (m-1)e^{-Nv_{\min}/200}\le1/8,\qquad
 e^{\min\Gamma_{ij}}>384\cdot9^8(N+1)^3 m^4 (5+N\log10)
$$
where the minimum is over distinct pairs. Using $m\le N+1$ and taking the contrapositive proves (12). Finally the angle is $\arcsin\sqrt{v_{ij}}$, giving the stated orders.
