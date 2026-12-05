# Three consecutive triplet numbers at the physical target

Set $G=63/100$ and $h=9/100$. In a periodic even box of side lengths at least four, let $D$ count the triplet dimers and $E_D$ be the energy of the singlet product. A density matrix may have arbitrary coherence and spin entanglement. Assume its allowed values of $D$ form a set whose consecutive runs each have length at most three. This allows, for example, a coherent superposition with precisely $n,n+1,n+2$ triplets at arbitrarily large $n$. The condition concerns the total count, regardless of the positions or sizes of its connected groups.

For every sequence of such boxes and states with $\langle D\rangle\to\infty$,
$$
\liminf\frac{\langle H(G)-E_D\rangle}{\langle D\rangle}
\ \ge\ c_3=1-h-5G/4-\frac{G}{\sqrt{2}\,g}(1-h-5g/4-\kappa).
$$
Here $g$ and $\kappa$ are any of the full-space certificates with $H(g)-E_D\succeq\kappa D$ for which the coefficients below have the indicated signs. Taking $g=3013/5000$ and even dropping the positive gap term gives $c_3>33/5000$ in units of intradimer exchange. No positive lower bound on the triplet density is assumed. The assertion is asymptotic in the expected number of triplets. It leaves bounded triplet counts and coherent states supported on four or more consecutive counts for further analysis.

## Phase rotation and locality

Write $H(g)-E_D=A_g+g(B_++B_+^*)$, where $[D,B_+]=B_+$ and $[D,A_g]=0$. The diagonal operator here preserves the entire occupation pattern and can act nontrivially on the spin wave function. Put $A=A_g-\kappa D$. The incident-spin bound gives $A\succeq bD$ for $b=1-h-5g/4-\kappa>0$. Also $A\preceq C D$ for a constant independent of volume. Since conjugation by $\exp(i\theta D)$ only rotates the raising term,
$$
A+g(e^{i\theta}B_++e^{-i\theta}B_+^*)\succeq0\qquad(\theta\in\mathbb R).
$$
[Hamiltonian and fixed-occupation estimate](parity.md)

For $M\ge4$, put $R=(D+M)^{-1/2}$, $X=R(A+M)R$, $Y=gRB_+R$. Then $\min(b,1)I\preceq X\preceq\max(C,1)I$. We will use the following volume-uniform estimate
$$
\|[X,Y]\|+\|[Y,Y^*]\|=O(1/M).
$$
To verify it, decompose each of $A,B_+,B_+^*$ into bounded terms on at most two adjacent dimers. For the planar raising term on an arrow $i\to j$, the local operator contains $T_i$ and the block from the singlet to the triplet at $j$. Each term and its adjoint annihilate the all-singlet vector on its support. In a commutator only overlapping terms survive. These terms and their adjoints still annihilate the local vacuum on their union. The number of terms containing any one dimer stays bounded in the periodic boxes under consideration.

For each such sum $L$, including the unscaled commutators, and the spectral projections $P_n$ of $D$, this gives $\|P_m L P_n\|\le C_L\sqrt{mn}$. Indeed the projector onto the complement of the vacuum on a support $F$ is bounded by $\sum_{i\in F}Q_i$. Insert that projector on both sides of each summand, apply Cauchy–Schwarz to the sum over supports and use the bounded incidence per dimer.

For operators $O_p,O_q$ of degrees $p,q\in\{-1,0,1\}$, the $(n+p+q,n)$ block of their normalized commutator is the corresponding block of
$$
\frac{1}{\sqrt{(n+M)(n+p+q+M)}}
\left(\frac{O_pO_q}{n+q+M}-\frac{O_qO_p}{n+p+M}\right).
$$
A nonexistent intermediate sector contributes zero. Subtract the products using a common denominator, then use the preceding bound on $[O_p,O_q]$ and the $O((n+2)^2)$ bound on each product block. The resulting norm is at most a constant times $(n+2)/(n+M)^2+(n+2)^2/(n+M)^3$. Each fixed-degree operator maps different input sectors to orthogonal output sectors, so the maximum block bound suffices. The extra scalar in $X$, namely $M/(D+M)$, varies by at most $1/M$ between adjacent sectors. This proves the estimate.

## The raising operator at large occupation

Define $T=X^{-1/2}YX^{-1/2}=g(A+M)^{-1/2}B_+(A+M)^{-1/2}$. Its numerical radius is at most $1/2$ by the phase-rotated positivity inequality. Its norm is uniformly bounded, for example by polarization. Uniform polynomial approximation of $x^{-1/2}$ on the fixed spectral interval of $X$ and the commutator estimates imply $\|[T,T^*]\|=o(1)$ as $M\to\infty$, uniformly in the box.

It follows that $\limsup_{M\to\infty}\sup_{\rm boxes}\|T\|\le1/2$. Here is an elementary argument. For fixed integer $r\ge1$ the norm difference between $(T^*T)^r$ and $(T^*)^r T^r$ tends uniformly to zero by commuting adjacent factors. For $R_0>1/2$, the resolvent on $|z|=R_0$ has norm at most $(R_0-1/2)^{-1}$, since the real part of the rotated operator $z-T$ is bounded below by $(R_0-1/2)I$. Cauchy's integral formula bounds $\|T^r\|$ by $R_0^{r+1}/(R_0-1/2)$. Take the upper limit over $M$, the $r$-th root, then $r\to\infty$ and $R_0\downarrow1/2$.

## Compression to allowed triplet counts

Take a purification $\psi$ and let $\phi_n=P_n(A+M)^{1/2}\psi$, with the physical operators extended by the identity on the purifying system. Since $T$ raises the number by exactly one, only consecutive sectors contribute to $\langle B_++B_+^*\rangle$. The adjacency matrix of a path on three vertices has largest eigenvalue $\sqrt{2}$, and paths on one or two vertices have smaller norm. On every allowed run the sum of neighboring products of norms is therefore at most $\cos(\pi/4)\sum_n\|\phi_n\|^2$. This is the scalar path inequality, also related to the numerical-radius bound for nilpotent operators. [Haagerup and de la Harpe, 1992](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-haagerup/1990s/1992_The_numerical_radius_of_a_nilpotent_bounded_operator_on_a_Hilbert_space.pdf)

Consequently, for any sufficiently small $\epsilon>0$, some finite $M=M(\epsilon)$ works in every box and gives
$$
g|\langle B_++B_+^*\rangle|\le
(1+\epsilon)\cos(\pi/4)(\langle A\rangle+M).
$$
Put $s=G(1+\epsilon)\cos(\pi/4)/g<1$. The incidence estimate with residual exchange coefficients $G-sg$ and $(1-s)h$ in the diagonal operator gives
$$
\langle H(G)-E_D\rangle\ge[1-h-5G/4-sb]\langle D\rangle-sM .
$$
Divide by $\langle D\rangle$, take the lower limit in the family of states, then let $\epsilon$ tend to zero. This proves the stated result. It also implies a volume-independent finite upper limit on the expected triplet count of any strictly lower-energy state with this support restriction. The argument supplies no practical numerical value for that finite upper limit.

## Consequence for unrestricted count distributions

For a general state put $p_n=\|\psi_n\|^2$, $a_n=\langle\psi_n,A\psi_n\rangle$ and
$$
r_{\rm count}=\frac{\sum_n\sqrt{a_n a_{n+1}}}{\sum_n a_n}.
$$
For any sequence with $\langle D\rangle\to\infty$ and $\langle H(G)\rangle\le E_D$, one must have $\liminf r_{\rm count}\ge r_0$, with $r_0$ from the parity estimate. In the preceding proof the quantities entering the adjacent-sector bound are $a_n+Mp_n$. For fixed $M$, the two sequences of square roots differ in squared Euclidean norm by at most $M$. Their adjacent-product sums therefore differ by at most $2\sqrt{M\sum_n a_n}+M$. Since $b\langle D\rangle\le\sum_n a_n\le C\langle D\rangle$, the relative error tends to zero. Along a subsequence whose overlap stayed below $r_0$ by a fixed amount, choose $\epsilon$ sufficiently small and repeat the diagonal-energy estimate to get a positive limiting lower bound per triplet. This proves the claim.
