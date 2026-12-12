# A filtered energy inequality and a compensated increment test

Denis Titov · 12 December 2026 · Part VI of [PC‑4616](README.md)

Use the [orthogonal high and low projections $P,Q$ of Part V](thermal.md), $E_L(x)=|Qx|^2/2$ and $E_H(x)=|Px|^2/2$. The fixed external force is in $Q$ for all large $R$. For the **whole** path $3/4<\chi<1$ we prove
$$
 \mathbb E\int_0^T \sup_{s\le t\le T}
 [E_L(x_t)-E_L(x_s)-W^f_{st}]_+\,ds\longrightarrow0.            \tag{27}
$$
In contrast with [Part II](energy.md), the starting time is averaged. In particular (27) does **not** include a separate inequality from time zero. It concerns global energy in space. We then give a necessary and sufficient compactness test using the **unfiltered** measured increments with a deterministic subtraction.

## 1. A comparison law at a typical start

Use $\mu=\gamma_1^L\otimes\gamma_\theta^H$, the product of centered Gaussians of scalar variances 1 and $\theta$ on the two spaces. For the laws $p_s$ of the process,
$$
 \int_h^T\theta H(p_s\mid\mu)\,ds=o(1).                          \tag{28}
$$
The low reference variance one is a choice of units. This is an entropy multiplied by the small temperature, not a statement of closeness in total variation.

For a positive diagonal covariance $\Sigma$, use the classical Gaussian logarithmic Sobolev inequality of Gross,
$$
 H(p\mid\gamma_\Sigma)\le
 \tfrac12\int |\Sigma^{1/2}\nabla\log(p/\gamma_\Sigma)|^2p .
$$
See also [the entropy and Fisher information argument in §3](https://arxiv.org/pdf/1812.02703). To recall the normalization, reduce to unit covariance by linear change of variables. For $w=p/\gamma_I$ the Ornstein–Uhlenbeck averaging operator $T_t w(x)=\mathbb E w(e^{-t}x+\sqrt{1-e^{-2t}}Z)$, $Z$ standard Gaussian, differentiates entropy to minus the Fisher integral. By $\nabla T_t w=e^{-t}T_t\nabla w$ and Cauchy–Schwarz that integral is bounded by $e^{-2t}$ times its initial value. Integrate to equilibrium. First use smooth positive densities bounded above and away from zero, then approximate their square roots in Gaussian $H^1$ by truncation, spatial cutoff, smoothing and adding a positive constant before normalization. Lower semicontinuity of entropy gives the inequality for finite Fisher integral.

Apply this with covariance $\delta Q+\theta P$, then change the low reference variance from $\delta$ to 1. The low quadratic term of size $1/\delta$ cancels. Writing $I_L(p)=\int|Q\nabla\log p|^2p$ and using $\int Qx\cdot\nabla p=-m$, the result is
$$
 \theta H(p_s\mid\mu)
 \le \tfrac12\mathbb E|Pe_s|^2+\tfrac{\theta\delta}2 I_L(p_s)
    -m\theta+\theta\mathbb E E_L(x_s)-\tfrac{m\theta}2\log\delta .
$$
All terms are legitimate for almost every $s\ge h$ by [Part V, (23)](thermal.md). In particular $\theta^2\int_h^T I_L(p_s)\,ds\le C_T R(1+b_R)$ since the smallest eigenvalue of $D$ is at least $R^{-1}$ and $\theta\nabla\log p_s=e_s-x$. Take $\delta=\theta/R^2$. Then (24), $m\theta=O(R^{-1/2})$, $(1+b_R)/R\to0$ and (7) give (28).

## 2. Work comparison and time maximum

For an interval $s<t$, the work-weighted kernel of [Part I](kernels.md) satisfies $\int q_{st}(y,dz)\,dy\le dz$. On a ball this is equation (3) acting on initial density one, bounded above by one by the maximum principle. Increasing the balls gives the assertion without any restriction on the length of the interval.

Start the same stochastic dynamics at time $s$ with law $\mu$. With
$$
 A_{st}=E_L(x_t)-E_L(x_s)-W^f_{st}-\theta E_L(x_t),
$$
one has $\mathbb E_{\mu,s}\exp(A_{st}/\theta)\le1$. Indeed using $y=x_s,z=x_t$ converts the integral to
$$
 \iint e^{-E_L(y)}\,\mu(z)\, q_{st}(y,dz)\,dy\le1,
$$
where $\mu(z)$ denotes its density. This uses cancellation of the **high** Gaussian at the start. It avoids a factor exponential in the number of high modes.

Let $t_i\ge s$ be any $N$ deterministic times. Under the reference start, $\mathbb E_{\mu,s}\exp(\max_i[A_{st_i}]_+/\theta)\le 1+N$. The path likelihood ratio for a start $p_s$ instead of $\mu$ is just $p_s(x_s)/\mu(x_s)$, because subsequent transitions are identical. Jensen's inequality after dividing by this ratio yields
$$
 \mathbb E_{p_s,s}\max_i[A_{st_i}]_+
 \le\theta H(p_s\mid\mu)+\theta\log(1+N).
$$
Take the mesh of [Part III](limits.md) of width at most $R^{-10}$, including $s$ and keeping all subsequent mesh points and $T$. The expectation of the error in passing from the mesh to the continuous supremum tends to zero uniformly in $s$. In detail, on the good energy and Brownian event used there, each velocity variation within a mesh interval is bounded by $C(R^{-11/2}+\sqrt{b_R d_*}R^{-4})$, and the velocity norm is at most $C R$. Their product goes to zero. Work on a mesh interval is $O(R^{-9})$ for a bounded force. The complement has probability smaller than every fixed inverse power and contributes $o(1)$ by (7) via Cauchy–Schwarz. The missing term $\theta E_L(x_t)$ costs $O(\theta(1+b_R))$ in expectation. Integrating the mesh estimate and using (28) gives (27) on $[h,T]$ for starting times. The remaining starts cost $O(h(1+b_R))$ by (7). This proves (27).

## 3. Strong tightness after removing only the thermal band

Let $v_R=Q u_R$. On any given sequence $R\to\infty$, tightness of $v_R$ in strong $L^2([0,T]\times\mathbb T^3)$ is equivalent to the following condition for some deterministic $r_j\downarrow0$ and every $\varepsilon>0$,
$$
 \lim_{j\to\infty}\limsup_{R\to\infty}
 \Pr\left\{\left|\int_0^T S_2(u_R,r_j,t)\,dt
                  -\tfrac23 T b_R\right|>\varepsilon\right\}=0 .\tag{29}
$$
In the subtraction use $b_R=n\theta$ with the **actual** number of modes and actual covariance normalization. One must take the inner limit at fixed $r_j$. An order-of-magnitude estimate for the temperature need not suffice.

By (26) the condition is equivalent to the vanishing in this sense of the integrals of $S_2(v_R,r_j,t)$. Necessity follows by uniform translation continuity on compact sets. For sufficiency, [Part III](limits.md) gives the uniform high-frequency tail condition in probability, since $F$ is bounded below away from zero for arguments at least one. It also gives tightness of the total integrated squared norm in probability. Indeed for each fixed $r_j>0$, $F(r_j|k|)\ge c\min(1,r_j^2)$ for every nonzero $k$. For any prescribed failure probability choose $j$ making the probability of an integral greater than one sufficiently small. Finitely many early indices are harmless.

For any fixed real solenoidal Fourier test $\phi$, eventually in the low band, write
$$
 \langle v_R(t),\phi\rangle =
 \langle u_0,\phi\rangle+
 \int_0^t\{\langle v_R\otimes v_R,\nabla\phi\rangle+
                    \langle f,\phi\rangle\}\,ds+\epsilon_R^\phi(t).
$$
The error tends to zero in probability in $C[0,T]$ by (25), by the fixed-mode Brownian amplitude going to zero, and by the viscous bound $C_\phi R^{-1} T\sqrt{E_*}$ from Part II. Hence each such coordinate has tight supremum by the integrated energy bound. For time equicontinuity of the integral, split its bound by $C_\phi\int_I \|v_R\|_2^2$ on a time interval $I$ into the contribution of a fixed finite projection, bounded by its tight squared supremum times $|I|$, and the remaining squared tail, arbitrarily small in probability over the entire horizon by increasing the projection. The error term is already tight in continuous paths. This proves path tightness of each coordinate. Finite projections and small tails imply strong space-time tightness by the finite-net argument of Part III.

## 4. What an extracted law satisfies

Under (29) take joint subsequential convergence of $v_R$ in strong space-time $L^2$ and in each continuous Fourier coordinate. Include the countably many vanishing residuals above and the random integral in (27). By almost sure representation, strong convergence passes the quadratic term in $L^1$, so the limit satisfies the weak Euler equation with initial term $u_0$. Each Fourier coefficient is continuous and has its deterministic initial value. On a further subsequence, at almost every $s>0$ there is strong spatial convergence and the nonnegative error inside the integral (27) vanishes. This follows by extracting summable errors in measure on probability times time, or pathwise from the two convergent integrals. The work converges uniformly over subintervals by strong space-time convergence. For every such path and start, taking finite sums of terminal Fourier energies first and then increasing them gives
$$
 \tfrac12\|v(t)\|_2^2\le\tfrac12\|v(s)\|_2^2+
               \int_s^t\langle v(r),f(r)\rangle dr
 \quad\text{for every }t\in[s,T].
$$
This yields a weakly continuous $L^2$ representative away from zero. For $\chi\le11/12$ the uniform energy moments (7) give weak $L^2$ continuity also at zero, by adding the energy supremum as a tight real coordinate. For $\chi<11/12$ the high-band energy tends to zero in space-time mean by (22), and the full initial-time inequality follows from Part III. At and above $11/12$ no such initial energy bound by $\|u_0\|_2^2/2$ is claimed. For $\chi>11/12$ even a uniform-in-time $L^2$ bound down to zero requires additional control. The initial term in the weak equation and continuity of each fixed Fourier coordinate still hold.

Positive limiting variance of a bounded continuous one-coordinate observable, for example the arctangent of a real Fourier coefficient, could be tested by independent copies exactly as in Part III, with no moment assumption for the bounded observable. A nonconstant coordinate of finite second moment would also have positive ordinary variance. None of (22), (27), (29) supplies the necessary positive lower bound. Even when the omitted band has diverging energy, its direct force against resolved smooth tests disappears. The possible selection of different macroscopic solutions through the history of the retained modes is precisely what remains to be established.
