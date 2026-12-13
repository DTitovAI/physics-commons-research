# A size-independent transfer estimate for a fixed number of tensor factors

Denis Titov · Independent researcher · Common appendix to PC-2943 and PC-2944

## 1. Exact step and a moving decomposition

Use the normalized planar coordinates of [the mode calculation](modes.md). Denote by $P$ the one-site Perron–Frobenius operator of the smooth uniformly expanding circle map $f$, relative to Lebesgue measure. Write $\rho$ for its invariant density, $\int b\rho=0$ and
$$
 \gamma=\tfrac12\int b^2\rho +\sum_{j\ge1}\int b(b\circ f^j)\rho>0 .
$$
The single-site input is the spectral gap on $BV$ from [Canestrari, Liverani and Olla, Appendix A, Theorem A.2](https://arxiv.org/abs/2310.13338). If necessary apply the expanding estimate to an iterate and bound the finitely many intervening powers. An expanding circle covering is exact topologically since lifted intervals grow until they cover the circle. In particular there is no cyclic peripheral part. On zero-integral densities use the equivalent norm
$$
 |v|_*=\sup_{j\ge0}\theta^{-j}\|P^j v\|_{BV},
$$
where the decay rate is chosen strictly below $\theta<1$. Thus $P$ has norm at most $\theta$ on this space $V$.

Take a tensor of a fixed number $d$ of copies of $z$ and $\bar z$, including $zz^*$ and $(zz^*)^{\otimes 2}$ by reordering. Denote by $A_d$ the sum of $B$ in the slots and by $M_d$ the sum of $i b(\theta_x)$ on momentum slots at $x$, with negative sign for conjugates. Use $\delta=\sqrt\epsilon$. During one interval of length $\epsilon$, the tensor evolves by exactly
$$
 \exp(\delta M_d+\delta^2 A_d).                                  \tag{5}
$$
The phase then advances by the product map. The vector density at step $n$ represents the tensor moment against test functions of the current phases, pushed forward from time zero. Thus (5) acts before the product transfer, with no independent redraw in time.

At site $j$ let $\rho_{j,n}=P^n\rho_{j,0}$ for its initial probability density. Write any one-site density as $s\rho_{j,n}+v$, $\int v=0$, with norm $|s|+|v|_*$. A uniform $W^{1,1}$ bound on initial densities suffices. The uniform logarithmic derivative bound in PC-2943 implies this by integration. The coordinate operator for multiplication by $b$ is
$$
 (s,v)\mapsto (u,\ b(s\rho_{j,n}+v)-u\rho_{j,n}),
 \qquad u=\int b(s\rho_{j,n}+v).
$$
Its norm is uniformly bounded since $b$ is smooth. It differs by $O(\theta^n)$ from its stationary counterpart since $|\rho_{j,n}-\rho|_*\le C\theta^n$. Transfer to the next coordinates is exactly $(s,v)\mapsto(s,Pv)$.

Use the projective tensor product over all $N$ sites of these $\mathbb C\oplus_1 V$ spaces. Explicitly it is the sum over subsets of active (zero-integral) sites of the projective tensor spaces on those sites, with the sum of their norms. The empty subset is scalar. The projective norm on a component is the infimum, over representations by sums of products, of the sum of products of one-site norms, completed by continuity. A map on one site tensored with identities costs at most its one-site norm. This follows by applying it to each product in a representation. The direct sum description follows by expanding products and using the coordinate projections, or by taking it as the norm definition. Each component represents genuine densities via its product with inactive factors, continuously into $L^1$. Only the empty component contributes to the integral. No inverse bound in the reverse direction is used.

Take the $\ell^2$ sum of squared density-space norms over the physical tensor entries, followed by a square root. Denote the scalar array by $u$ and the nonempty components by $v$. Thus $\|u\|_2,\|v\|\le\|(u,v)\|\le\|u\|_2+\|v\|$. Product phase transfer is $\mathcal P=\operatorname{diag}(1,F)$, $\|F\|\le\theta$ since each nonempty component has a contracting factor. All these spaces are identified by their coordinates from one step to the next.

## 2. Uniform bounds and the stationary reduction

One entry of $M_{d,n}$ uses at most $d$ site multiplications in a sum, even when labels coincide. The scalar entries of $A_d$ have uniformly bounded absolute row and column sums by the periodized kernel of $\Omega$. Applying the scalar Schur bound to the array of norms proves uniform boundedness on the above space. The exact recursion and its stationary version are
$$
 T_n=\mathcal P\exp(\delta M_{d,n}+\delta^2 A_d),\qquad
 T=\mathcal P\exp(\delta M_{d,*}+\delta^2 A_d),\qquad
 \|T_n-T\|\le C|\delta|\theta^n.                                 \tag{6}
$$
Here the star in $M_{d,*}$ denotes use of $\rho$ at every site. The exponential series is norm-convergent, and comparison follows by telescoping its powers. The initial vector is $(u_0,0)$ by independence. For real physical $\delta$, $\|u_n\|_2\le1$ at every time by the pathwise unit norm of each tensor. In blocks write
$$
 T=\begin{pmatrix}U&V_1\\ W&D\end{pmatrix},\quad
 U=1+O(\delta^2),\quad V_1,W=O(\delta),\quad \|D\|\le\theta'<1.
$$
The missing first order in $U$ follows from centering. For small $|\delta|$, the lower row of $T_n$ gives $\|v_n\|\le C|\delta|$ uniformly by a geometric series. The smallness threshold may be chosen independently of the initial density bound. After a bounded number of steps depending on that bound, the marginal norms lie within one of the invariant norm. The finitely many earlier steps cost only a fixed factor by (6) and $v_0=0$.

Define the stationary reduced operator
$$
 S_\delta=\delta^{-2}\left(U-1+V_1(1-D)^{-1}W\right).             \tag{7}
$$
The singularity is removable. Its expansion, uniform in $N$, is
$$
 S_\delta=L_d+O(|\delta|),\qquad
 L_d=A_d+\gamma\sum_j H_{j,d}^2,                                 \tag{8}
$$
where $H_{j,d}$ is the generator $iP_j$ in each ordinary slot and $-iP_j$ in each conjugate slot, summed. For clarity, $M_{d,*}=\sum b_j H_{j,d}$ in density notation. The direct second order gives $A_d+\tfrac12\int b^2\rho\sum H_{j,d}^2$. The two first-order terms with $F^l$ between them give $\int b P^{l+1}(b\rho)\sum H_{j,d}^2$ for $l\ge0$. Different site labels give zero by independence and centering. The sums converge in norm by contraction on nonempty subsets. No derivative of an eigenvalue at a size-dependent spectral gap is taken here. Equation (8) is the Brownian site-rotation moment generator, with the precise factor of two in the variance.

## 3. Long-time comparison when the step shrinks

This section is needed for PC-2944. Write $R=V_1(1-D)^{-1}$, $w_n=u_n+R v_n$. Block multiplication gives the exact identity
$$
 \begin{pmatrix}1&R\end{pmatrix}(T-1)=\begin{pmatrix}\delta^2 S_\delta&0\end{pmatrix}.
$$
Consequently $\|w_n-u_n\|\le C\delta^2$ and
$$
 \|w_{n+1}-\exp(\delta^2 L_d)w_n\|
     \le C(|\delta|^3+|\delta|\theta^n).                         \tag{9}
$$
This uses (6)–(8) and the uniform bound on $L_d$. The Taylor error of the exponential is $O(\delta^4)$. As a sum of a skew-adjoint operator and nonpositive squares of skew-adjoint operators, $L_d$ generates a contraction in this Hilbert norm. Telescoping (9) gives at microscopic time $s\ge0$
$$
 \big\|\mathbb E Z^{(d)}_{\rm deterministic}(s)-
                  \mathbb E Z^{(d)}_{\rm Brownian}(s)\big\|_2
      \le C_d(1+s)\sqrt\epsilon .                                \tag{10}
$$
Both laws start with the same mechanical data. At a fractional last step the deterministic tensor changes by at most $C_d\delta$ on every path, since the physical generator has norm at most $C_d(1+\delta^{-1})$. The Brownian expectation changes by $O(\delta^2)$. Constants depend on the fixed degree, pinning, spring, map, forcing and uniform density bounds. There is no exponential factor in the elapsed time.

For PC-2943, (10) would grow too large. That proof keeps the exact operator (7) and uses a corrected Fourier observable.
