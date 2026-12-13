# Part III. Finite records and transfer through spectral cutoffs

Use the notation and the Fourier filter of [Part I](proof.md). For $T>0$ let $H_{N,T}$ denote (1) with an ordinary average on $[0,T]$. Use an endpoint of energy validity. Let $M,N$ be dyadic, $K\le M\le N/8$, and let $m=1+\log_2(N/(8M))$. Denote the orthogonal projection retaining $k_z=0$, $|k_h|\le M$ by $P_M^0$. Write $E(v)=\|v\|_2^2/2$. For
$A\ge (2M+1)\|v(0)\|_2$, $A>0$, we have

$$
 \begin{aligned}
 0\le D_T &:=\frac{E(v(0))-E(v(T))+\int_0^T(f,v)\,dt}{T}\\
 &\le \frac{E((I-P_M^0)v(0))}{T}
 +C\left[\frac{\nu N^2}{m}+\frac{\sqrt{H_{N,T}}}{N}+\frac1A+
 A\left(\frac{H_{N,T}}m+\sqrt{\frac{H_{N,T}}m}\right)\right]. \tag{10}
 \end{aligned}
$$

Here $C$ depends on the forcing cutoff, the filter and upper bounds on the rms speed on this interval and the force norm. At finite time one uses a bound on the actual force, since the long-time force estimate involved dropping an endpoint.

**Proof.** Run the proof of (2) on the indicated $m$ scales without dropping endpoints. The clipped energy at scale $L$ is
$$
 E_L^A=\phi_A(\|a_j\|_2)+\int\phi_A(w_j),\qquad
 \phi_A(x)=\tfrac12 x^2-\tfrac12 (|x|-A)_+^2 .
$$
It lies between zero and $E(v)$. In the upper bound for $D_T$ this leaves the initial deficit $E(v(0))-E_L^A(0)$ divided by $T$ and a nonpositive final term. At the start the horizontal clip is inactive. The low part of $w_j$ has sup norm at most $(2M+1)\|v(0)\|_2$ by counting planar Fourier modes. Its complement therefore dominates $(|w_j|-A)_+$ in absolute value. The square of its $L^2$ norm cancels at most the high-mode energy in the filtered scalar, by orthogonality. Consequently $E_L^A(0)\ge E(P_M^0v(0))$ for every scale. The scale sums and work estimates are precisely those of Part I with $m$ in the denominators. This proves (10).

For example, suppose the initial velocities have uniformly bounded energy and
$\lim_{M\to\infty}\limsup_{\nu\to0} E((I-P_M^0)v^\nu(0))=0$.
At fixed $T$ with the uniform bounds above, a positive lower bound on the total loss requires the logarithmic lower envelope of (3) for $H_{N,T}$. Choose $M$ fixed large enough to absorb the tail, then $A$ fixed large enough to absorb $C/A$, then take $N$ sufficiently large. If $H_{N,T}/m$ were below a sufficiently small constant, the other terms would contradict the assumed lower bound for every such $N\le\nu^{-1/2}$. This argument concerns observations **during** the interval.

## Two-point measurement and a flux consequence

For either averaging convention the instantaneous summand in (1) is exactly

$$
 N^2\|v_h\|_2^2-\sum_{|k|<N}(N^2-|k|^2)|\widehat a(k)|^2 .
$$

Thus separate time-averaged errors of at most $\eta_0$ in total horizontal energy (squared norm) and $\eta_1$ in the sum of absolute modal errors change the finite-record observable by at most $N^2(\eta_0+\eta_1)$. One may insert the measured value plus that allowance in (10). A scalar shell spectrum that pools all directions would generally lose the information on $k_z=0$.

Let $P$ be any fixed orthogonal projection onto a finite symmetric set of Fourier modes containing the forcing ball, acting on all components. Positive sign denotes net outward transfer. Its integrated rate follows by testing the projected equation:

$$
 \frac1T\int_0^T (P v,(v\cdot\nabla)v)\,dt
 =\frac1T\int_0^T ((f,v)-\nu\|\nabla Pv\|_2^2)\,dt
   + \frac{E(Pv(0))-E(Pv(T))}{T}.
$$

The pairing is distributional in space, with a smooth first factor. At fixed viscosity the limsup of this rate is at most $D$, and the liminf is nonnegative by the full energy inequality. Hence (2) and (6) simultaneously bound long-time mean net transfer through all such cutoffs. Even when $P$ depends on $\nu$, it is fixed during the time average. On finite intervals a change in high-mode stored energy can contribute to transfer without any corresponding dissipation. The estimates give neither an instantaneous flux law nor a prediction from initial covariance alone.
