# Diffusive energy transport at fixed fast period

Denis Titov · Independent researcher · PC-2943 · Proposed written solution

## Theorem

Use the periodic planar oscillator chain in [PC-2943](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2943), with unit springs, $m=\omega_0>0$, smooth uniformly expanding circle map $f$, smooth $b$ centered in its absolutely continuous invariant law and strictly positive Birkhoff variance $2\gamma$. At each site the force in the momentum equation is $\epsilon^{-1/2} b(f^{\lfloor s/\epsilon\rfloor}\theta_x)Jp_x$. Assume independent initial phases independent of the mechanical data with positive $C^1$ densities of uniformly bounded logarithmic derivative. Normalize total energy to $N$.

There exists $\epsilon_*>0$ such that for each fixed $0<\epsilon<\epsilon_*$, if the expected initial empirical energy measures converge weakly to $e_0$, then for every smooth periodic $\phi$, at every fixed $t\ge0$,
$$
 \lim_{N\to\infty}\mathbb E\,\pi_N(t)(\phi)
    =\langle e_0,\exp(t D(\epsilon)\partial_u^2)\phi\rangle .
$$
Here $\pi_N(t)(\phi)=N^{-1}\sum_x\phi(x/N)e_x(N^2t)$, with the physical energy in the question. The real diffusivity is strictly positive and finite, and satisfies
$$
 D(\epsilon)=\frac{1}{\gamma(m^2+2+m\sqrt{m^2+4})}+O(\sqrt\epsilon).
$$
Equations (11)–(13) below determine it at fixed period. This is a mean limit. No concentration statement at fixed period is required or claimed.

[Canestrari, Liverani and Olla](https://arxiv.org/abs/2310.13338), Theorem 2.7, obtain the heat equation when the fast period decays sufficiently rapidly with system size. Section 2.1 poses the fixed-period question. The principal point here is to reduce the full phase transfer at frequency zero in **time** while retaining its complete dependence on the small **spatial** frequency. A comparison that discards a fixed error per unit microscopic time would not give the theorem.

Read [energy coordinates and modes](modes.md) and [transfer estimate](transfer.md), Sections 1–2. Those appendices are part of this proof. In particular $z=(\Omega q,p)/\sqrt{2N}$ in terms of the original data, $C=zz^*$, $\delta=\sqrt{\epsilon}$. Throughout, bounds on operators and Taylor remainders will be independent of the ring size.

## 1. Twisting the transfer

Use the two-slot space $(z,\bar z)$ from (5). For a stationary reference density at each site, simultaneous translation of the two mechanical labels and of all phase labels commutes with the transfer. For an array $X$ of density coordinates, let
$$
 (\mathcal F_k X)_d=\sum_x e^{-ikx}\,\sigma_{-x}X_{x,x+d},
$$
where $\sigma_{-x}$ renames site $x$ as zero, moving the active phase labels with it. Translation is an isometry on the density coordinates. This map has norm at most $\sqrt N$ by Cauchy–Schwarz. At grid $k=2\pi l/N$ it intertwines the stationary transfer with a transfer $T(k)$ acting on relative sequences. The scalar component agrees with Section 3 of the mode calculation.

Here are explicit rules both for this assertion and for a continuous twist. In the exponential, an input pair $(x+a,x+d)$ in the first-slot convolution contributes with factor $e^{ika}$, relative index $d-a$ and density relabeling $\sigma_a$. In the second slot the pair $(x,x+d+a)$ has relative index $d+a$ and no phase factor or relabeling. Multiply by the appropriate entries of the real $B$ in each slot. Sum over all $a\in\mathbb Z$ using the infinite-line kernel, reducing site labels modulo $N$ **after** applying the factor. The magnetic multiplier at the current output indices is $i(1_{\text{first }p} b_0-1_{\text{second }p} b_d)$ in density coordinates. Finally apply product transfer. These rules follow by changing $x$ in the sum, then using the exponential series. At non-grid $k$ they just define an analytic interpolation. For $|\Im k|$ small the sum of absolute coefficients, even with any fixed number of powers of $a$, is uniformly bounded by exponential decay. Each shift on the relative space is bounded with norm one. Equations (6)–(8) thus apply to this stationary twist in a uniform complex disk, with no need to estimate the norm of a product of $N$ perturbations.

With the corresponding blocks denote the exact reduced operator by
$$
 S_{N,\delta}(k)=\delta^{-2}\left(U(k)-1+
               V_1(k)(1-D(k))^{-1}W(k)\right)=L(k)+O(|\delta|).       \tag{11}
$$
Here $D(k)$ is a fast block, distinct from the scalar thermal diffusivity. At $k=0$, $S_{N,\delta}(0)I=0$ because the constant identity covariance times invariant phase density stays fixed pathwise. Also $\ell S_{N,\delta}(0)=0$ because integrated trace is conserved for arbitrary density-valued matrices, including centered ones. In particular $\ell V_1(0)=0$. These statements also follow by taking the zero mode of the exact dynamics. Relabeling every site by its negative takes the twist to $-k$, including for the interpolated kernel.

## 2. Fixed-period coefficient and the limit in size

Use Section 4 of [modes.md](modes.md) with $S=S_{N,\delta}$. More explicitly, write
$$
 b_N=\ell-\ell S Q (Q S Q|_Q)^{-1}Q,\qquad
 a_N(k)=b_N(k) S(k)I,\qquad
 d_N(\delta)=-\tfrac12 a_N''(0).                                  \tag{12}
$$
Here $b_N$ is a row functional, distinct from the prescribed force $b$. The inverse exists uniformly for small $\delta$ and $k$ because the inverse on $Q$ at $(0,0)$ is uniform. The exact relation $b_N S=a_N\ell$ eliminates the complement of the energy row. Reflection gives $a_N(-k)=a_N(k)$, so $a_N(0)=a_N'(0)=0$. By the analytic bound and (3),
$$
 a_N(k)=-d_N(\delta) k^2+O(|k|^3),\qquad
 d_N(\delta)=\langle(\omega')^2\rangle_N/\gamma+O(|\delta|).
$$
The following argument proves existence of
$$
 D(\epsilon)=\lim_{N\to\infty}d_N(\sqrt\epsilon).                   \tag{13}
$$

Identify scalar relative sequences with sequences on a centered set of representatives, using zero extension to $\ell^2(\mathbb Z;\mathbb C^{2\times2})$. Let $P_N$ denote restriction to these representatives. For each fixed small complex $k$, the reduced operators in (11) converge strongly in this identification. Indeed truncate $(1-D)^{-1}$ to a finite geometric series, the transfer exponentials to polynomials and the convolution range to $|a|\le A$. The norm errors can be made arbitrarily small uniformly in $N$, in that order, at fixed $\delta>0$. The bounds are respectively geometric, exponential-series tails and an exponentially small convolution tail in a smaller twist disk. For a finitely supported scalar input the truncated computation uses only finitely many relative sites and active phase labels. Multiplication can introduce only a label of the current pair. Relabeling moves these labels by bounded distances, and the bare transfer preserves the set of active sites. Inactive sites stay scalar except when explicitly multiplied. The scalar output is therefore identical on all sufficiently large rings and on the line. This proves the asserted convergence by density and the uniform norm bound. This argument uses only finite products in each truncation.

The limit $S_\infty(k)$ is close in norm to the line version of $L(k)$ by (11) and the same finite-range argument for $L$. Thus $Q S_\infty Q$ is invertible on $Q$ by the infinite-volume inverse proved in Section 3 of [modes.md](modes.md). For $x=(Q S_\infty Q|_Q)^{-1}y$ the residual
$$
 (Q S_{N,\delta} Q)P_N x-P_N y\longrightarrow0
$$
in norm, since $Q$ deletes only the trace at displacement zero and commutes with restriction. Applying the uniform inverse bound proves strong convergence of these inverses. The scalar $a_N(k)$ therefore converges pointwise in the disk. Its uniform bound and the Cauchy integral on a smaller circle give convergence of $a_N''(0)$. By (4), the real part of the limit (13) is positive for sufficiently small $\epsilon$, and the asserted expansion holds. Reality also follows from the physical limit below, avoiding any reality assumption on a non-grid twist.

## 3. From elimination to actual time evolution

For a grid mode define $R_N(k)=V_1(k)(1-D(k))^{-1}$ and the row on the full, untransformed state
$$
 \mathcal B_k=2 b_N(k)[1,R_N(k)]\mathcal F_k,\qquad
 \mathcal E_k=2\ell [1,0]\mathcal F_k.
$$
The distinction between a stationary reference and the actual initial phases matters here. Both rows are defined on the abstract scalar and centered coordinates. Since $\ell V_1(0)=0$, $b_N(0)=\ell$, and derivatives are uniformly bounded,
$$
 \|\mathcal B_k-\mathcal E_k\|\le C\sqrt N |k|,\qquad
 \mathcal B_k(T-1)=\epsilon a_N(k)\mathcal E_k.                  \tag{14}
$$
The second identity follows by multiplying the two blocks in (11). For the actual step $T_n$ with varying marginal densities one has
$$
 \|\mathcal B_k(T_n-T)\|\le C\sqrt N |k|\theta^n.                 \tag{15}
$$
For the difference row in (14) this is (6). To prove it for $\mathcal E_k$, note that $\mathcal E_k\mathcal P=\mathcal E_k$ and $\mathcal E_k M_{2,n}=\mathcal E_k M_{2,*}=0$. Diagonal trace entries have cancelling multipliers even before integration. Also $\|\mathcal E_k A_2\|\le C |k|\sqrt N$ by the commutator of the diagonal modulation with $B$, as in (1). Write $X_n=\delta M_{2,n}+\delta^2 A_2$ and $X$ for its stationary version. In $\mathcal E_k(e^{X_n}-e^X)$ the leftmost factor of each positive power reduces to $\delta^2\mathcal E_k A_2$. The remaining difference of powers is bounded by a constant times $\theta^n$ after summation, by (6)'s multiplier estimate. This proves (15). In particular a transient at the beginning does not leave a spurious change of order one in the energy mode.

For the actual lifted state $Y_n=(u_n,v_n)$, $\|Y_n\|\le C$ by the physical and fast-coordinate bounds in [transfer.md](transfer.md). Put $f_n=\mathcal E_k Y_n$ and $w_n=\mathcal B_k Y_n$. We have $|f_n|\le1$, $|w_n-f_n|\le C\sqrt N|k|$, and
$$
 w_{n+1}=(1+\epsilon a_N) w_n+
             O\big(\sqrt N |k|(\epsilon |a_N|+\theta^n)\big).
$$
For $n\le N^2 t/\epsilon$ and fixed $l$, $n\epsilon |a_N|\le C_{l,t}$. Summation gives
$$
 f_n=(1+\epsilon a_N(k))^n f_0+O_{l,t}(N^{-1/2}).
$$
The fractional last interval changes $F_k$ by at most $C\epsilon |k|$ since the magnetic rotations commute with this energy test and the Hamiltonian commutator has norm $O(|k|)$. Taking $n=\lfloor N^2t/\epsilon\rfloor$ now gives the limit multiplier $\exp(-4\pi^2 l^2 D(\epsilon)t)$. To check its reality, take initial unit normalized momentum at site zero, zero positions and invariant product phases. Reflection makes the expected $F_k$ real and $f_0=1$. For $l=1$ the limiting exponential is real for every $t>0$, forcing $\Im D(\epsilon)=0$.

Finally (1) applies at both ends. First take a trigonometric polynomial test, then use uniform approximation and conservation of total energy. This proves the theorem. In particular the norm used for the non-energy correction costs $\sqrt N$, absorbed by its factor $|k|=O(N^{-1})$. The fast period is fixed before the size limit throughout.
