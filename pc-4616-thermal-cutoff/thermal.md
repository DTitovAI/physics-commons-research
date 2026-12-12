# Separating the thermal band without a Gaussian ansatz

Denis Titov · 12 December 2026 · Part V of [PC‑4616](README.md)

## 1. Statement on the whole cutoff path

Use [Parts I](kernels.md) and [II](energy.md). In particular $R=\mathrm{Re}$, $\theta=c_T R^{-11/4}$, $n\asymp R^{3\chi}$, $b_R=n\theta$ and $3/4<\chi<1$. Put $K=\lfloor R^{3/4}\rfloor$. Let $Q$ project onto $|k|\le K$ and $P=I-Q$. Write $v=Qx$ for the retained lower field in real orthonormal coordinates and $m=\operatorname{rank}Q$. Our high band $P$ includes all retained modes above $K$. In particular $m\theta=O(R^{-1/2})$ and the least damping $d_H$ there is at least $cR^{1/2}$.

For every real symmetric matrix $A=A_R(t)$ of operator norm at most 1, deterministic and measurable in time,
$$
 \mathbb E\int_0^T
 \left|x_t^TA x_t-v_t^TA v_t-\theta\operatorname{tr}(P A)\right|\,dt
 \ \le C_T\left[(1+b_R)(h+d_H^{-1/2})
             +\sqrt{\theta(1+b_R)}\right]=o(1).                  \tag{22}
$$
Here $h=1/d_*$ as in Part I. The error goes to zero in **absolute units** even when $b_R\to\infty$, because $b_R=o(R^{1/4})$. The bound is uniform in the choice of test, with the expectation outside the absolute value but no supremum inside the probability integral. It also allows bounded measurable deterministic time dependence of the test. It does not imply total variation convergence of the high-dimensional law to equilibrium.

## 2. Integrated Fisher estimate

Let $p_t$ be the density from deterministic initial data and $g_\theta$ the centered Gaussian density of covariance $\theta I$. Use $H(p\mid g)=\int p\log(p/g)$ and the vector
$$
 e_t(x)=x+\theta\nabla\log p_t(x).
$$
The energy-weighted entropy production estimate is
$$
 \int_h^T \mathbb E\|D^{1/2}e_t(x_t)\|^2\,dt
 \le \theta H(p_h\mid g_\theta)+\mathbb E W^f_{hT}
 \le C_T(1+b_R).                                                \tag{23}
$$
The bound at $h$ follows from (2) and (7) since the factor $\theta^{-n/2}$ in the density bound cancels the Gaussian normalization. The work is controlled by (7). No entropy is ascribed to a point mass at time zero.

Here is a justification of (23) at each fixed cutoff. For $\mathcal H(p)=\int p\log p$ the forward equation yields
$$
 \mathcal H(p_T)-\mathcal H(p_h)
 \le (T-h)\operatorname{tr}D
       -\theta\int_h^T\int (\nabla p_t)^TD\nabla p_t/p_t\,dx\,dt .
$$
Indeed use the convex function $F_\delta(s)=(s+\delta)\log(1+s/\delta)-s$ and a smooth spatial cutoff equal to one on a ball growing to the whole space. The drift has divergence $-\operatorname{tr}D$, so its bulk term is $\operatorname{tr}D\, (sF'_\delta-F_\delta)$, between 0 and $\operatorname{tr}D\,s$. The diffusion gives the negative quadratic term with denominator $s+\delta$. At fixed $\delta>0$ the cutoff errors tend to zero by the uniform density bound for $t\ge h$, the finite moments and the at most quadratic drift. In the diffusion error one integrates by parts to put the second derivatives on the cutoff. Local differentiation is valid by uniform ellipticity at fixed cutoff, or by interior approximation in the forward equation. Add $(1+\log\delta)s$ to the entropy integrand at both endpoints, which does not affect their difference. Now $s\log(s+\delta)+\delta\log(1+s/\delta)\to s\log s$. The positive part is controlled by a constant times $s$ and the negative part by the second moment and a Gaussian tail, using $s\log s\ge-|x|^2s-e^{-1-|x|^2}$. Send $\delta$ down to zero. This also proves finiteness of the integrated Fisher information.

Add the expectation of (9) to $\theta$ times this inequality. The two trace contributions are exactly the cross term in the square of $e_t$, since $\int x_i\partial_i p_t=-1$. Cutoff integration and Cauchy–Schwarz justify this identity for almost every time. Dropping the nonnegative terminal relative entropy proves (23). In particular
$$
 \int_h^T\mathbb E|Pe_t|^2\,dt\le C_T(1+b_R)/d_H.                \tag{24}
$$

## 3. Quadratic tests, including cross terms

At each time put $M=P A(P+2Q)$, so $\|M\|\le2$, $PM=M$, $x^T M x=x^TAx-v^T A v$ and $\operatorname{tr}M=\operatorname{tr}(PA)$. Let $F=x^T M x-\theta\operatorname{tr} M$. Integration by parts gives, for smooth bounded $g$ with bounded derivative,
$$
 \mathbb E [F g(F)]
 =\mathbb E [g(F) (Mx)\cdot Pe_t]
       +\theta\mathbb E [g'(F) (Mx)\cdot(M+M^T)x].
$$
This uses the full density, including any correlations with low modes. Use $g(z)=z/\sqrt{z^2+\varepsilon^2}$, with $z g(z)\ge|z|-\varepsilon$ and $|g'|\le1/\varepsilon$. Integrate and use (7), (24) and Cauchy–Schwarz. The cost on $[h,T]$ is at most
$$
 C_T\left(\varepsilon+(1+b_R)d_H^{-1/2}
                     +\theta(1+b_R)/\varepsilon\right).
$$
Take $\varepsilon=\sqrt{\theta(1+b_R)}$. The initial piece costs $O(h(1+b_R))$ by (7). This proves (22).

## 4. Consequences for actual observables

* **Energy.** The high-band squared norm has time-integrated absolute deviation $o(1)$ in expectation from $(n-m)\theta=b_R+o(1)$. This identifies the leading thermal contribution, including its normalization.
* **Momentum.** Against a fixed smooth solenoidal $\phi$, choose the quadratic form $\int u_i u_j\partial_j\phi_i\,dx$, scaling by a fixed constant to bound its norm. Its high trace vanishes. In a real transverse Fourier basis each high sine and cosine pair has constant summed tensor square, and each periodic derivative has zero integral. Consequently
$$
 \mathbb E\int_0^T
  |\langle u_R\otimes u_R-v_R\otimes v_R,\nabla\phi\rangle|\,dt
 \longrightarrow0 .                                           \tag{25}
$$
Here $u_R,v_R$ denote the velocity fields of $x,v$. The same holds for each smooth component test with zero spatial mean. This controls the **direct weak stress** of the removed band, including the mixed term. It does not justify replacing the dynamics by an autonomous lower-cutoff equation or asserting that the retained modes carry no memory of the noise.
* **Longitudinal increments.** For the [quadratic increment of Part III](limits.md), the diagonal multiplier $F(r|k|)$ there is bounded. For each fixed $r>0$, $F(y)=2/3-2(\sin y-y\cos y)/y^3$, so
$$
 \mathbb E\int_0^T |S_2(u_R,r,t)-S_2(v_R,r,t)-(2/3)b_R|\,dt\to0 . \tag{26}
$$
Indeed the trace error on the high band is $O_r(\theta\Lambda)=o(1)$ by summing $|k|^{-2}$, and $m\theta=o(1)$. For moving separations retain the exact trace in (22).

The next part uses the same dissipation estimate to establish a [filtered energy inequality and a compactness criterion](filtered.md) even where the full field cannot be strongly tight.
