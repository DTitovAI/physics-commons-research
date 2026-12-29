# A Gaussian code with one growing period and a finite-power certificate

This is the coding part of [the zero-loss line theorem](line.md). It supplies a high-probability decoding radius for one growing record. No independent uses of a periodic channel are required. The [companion bounds](filtered.md) give all changes needed when spectral loss is positive.

## 1. A comparison driven by the same noise

Let $b\ge3$ be odd. On the length-$b$ circle in retarded time write $K=-\partial_{tt}/\pi^2$, and use the normalized spatial integral $[\,\cdot\,]=b^{-1}\int_0^b(\cdot)\,dt$ without averaging over randomness. The launch has independent circular Gaussian coefficients of variance $p$ in the ordinary orthonormal modes $b^{-1/2}e^{2\pi i lt/b}$, $|l|\le (b-1)/2$. The independent driving Brownian motions are in the same modes, with variance rate $v$ per mode. All generated frequencies propagate.

Take $M=p+vz$, and use the same launch and optical noise in
$$
 dU=-i(KU+|U|^2U)\,dz+\sqrt v\,dB,\qquad
 dV=-i(KV+MV)\,dz+\sqrt v\,dB .
$$
Write $V=X+G$, with $X$ the noiseless linear wave and $G$ the independent noise component. At $z=1$ the map to $X$ is unitary on the $b$ coefficients. Only that map will be used by the decoder.

Put $W=U-V$ and introduce
$$
 y=[|W|^2],\qquad j=[|U-X|^2],\qquad
 g=\tfrac12[|U|^4]+[|K^{1/2}W|^2].
$$
At distance zero, $y=j=0$ and $g=p^2+o_{\Pr}(1)$. We give details justifying the following bounds up to integrated errors vanishing in probability. Put $F=|U|^2-M$, $L(A)^2=[|\operatorname{Im}(\bar A U)|^2]$. Then
$$
 \begin{split}
 [|U|^2]&=M+o_{\Pr}(1),\qquad [F^2]\le 2g-M^2+o_{\Pr}(1),\\
 y'&\le 2[F^2]^{1/2} L(V),\\
 j'&\le v+2[F^2]^{1/2} L(X),\\
 g'&\le 2vM+2[F^2]^{1/2} L(KV).
 \end{split}                                                     \tag{C1}
$$
The prime notation for stochastic quantities means upper bounds on drifts with martingale remainders as in §2. In the equation for $W$ the noise cancels and the remaining nonlinear forcing is $-iFU$ apart from the linear reference drift. Pairing with $\bar W$ leaves the imaginary part involving $\bar V$. The same calculation for $U-X$ leaves $\bar X$ and the variance drift $v$. The quartic derivative from dispersion is $2\operatorname{Im}[|U|^2\bar U KU]$. The gradient error contributes $2\operatorname{Im}[\overline{KW}FU]$. The $KU$ parts cancel since $[\bar U KU]$ is real. The remainder is $-2\operatorname{Im}[\overline{KV}FU]$. Complex Itô for $\frac12|U|^4$ adds $2v|U|^2$. All estimates apply to the continuum circle solutions of §2 of the line proof.

## 2. Why the stochastic remainders vanish

Stop at the first crossing of fixed high thresholds by the normalized mass or Hamiltonian $[|K^{1/2}U|^2+|U|^4/2]$. Their initial values are bounded by $p+o_{\Pr}(1)$ and $p/3+p^2+o_{\Pr}(1)$ using Gaussian concentration as below. The mass drift is $v$, and the Hamiltonian drift is at most $v/3+2v[|U|^2]$ since the mean of $\kappa_l=(2l/b)^2$ in the forced modes is at most $1/3$. The bracket rates of the mass and the derivative-energy martingales are $O(1/b)$ up to stopping by orthogonality and $\kappa_l\le1$ on the band. For the quartic part,
$$
 \sup |U|^3\le[|U|^3]+3\int_0^b |U|^2 |U_t|\,dt=O(b)
$$
up to the same stop. Hence $\int|U|^6=O(b^{5/3})$ and the bracket rate is $O(b^{-1/3})$ by Bessel's inequality and the squared normalization $b^{-2}$. The maximal inequality first gives the uniform mass approximation before stopping, then the Hamiltonian upper bound with a vanishing error. Taking the thresholds strictly above these integrated deterministic bounds implies the stopping probability tends to zero. The martingale for $g$ is only the quartic one. For $j$ the same mass argument applies after restricting the initial energy of $X$ to a fixed high bound. This proves the asserted uniform martingale controls on $[0,1]$.

For $X,G,V,KV$ at fixed $z$, a spatial average of a function of these fields with piecewise continuous polynomially bounded first derivatives and no jump in the function has variance $O(1/b)$ for the functions below. Indeed these waves are linear images of independent standard Gaussian coordinates with bounded operator norm into ordinary unnormalized spatial $L^2$. The squared gradient norm of the average is at most $C b^{-2}\int|\nabla f|^2$ by duality. Its expectation is $O(1/b)$ by the pointwise Gaussian moments. Gaussian Poincaré proves the assertion, with smoothing at corners. This applies also to the initial derivative field. Cauchy–Schwarz and integration give convergence of the fluctuations to zero in $L^1(dz)$ in probability. This does not require uniform concentration in $z$ of the comparison fields.

## 3. Gaussian truncation and the three error quantities

For each comparison field take the following deterministic upper bounds on the pointwise mean squared modulus and on the pointwise second moment of $\operatorname{Im}(\bar A V)$ divided by the given bound.

| $A$ | $s_A$ | $u_A$ |
|---|---|---|
| $V$ | $M$ | $0$ |
| $X$ | $p$ | $vz/2$ |
| $KV$ | $M/5$ | $2M/9$ |

For $X$ use independence of $G$. For $KV$ the discrete means of $\kappa_l,\kappa_l^2$ are $(1-b^{-2})/3$ and $1/5-2/(3b^2)+7/(15b^4)$ respectively. The mean of $(\kappa_l-1/3)^2$ is at most $4/45$ for $b\ge3$. Joint circular Gaussianity and reality of the covariance give
$$
 \mathbb E|\operatorname{Im}(\overline{KV}V)|^2
 =\tfrac12(\mathbb E|KV|^2\mathbb E|V|^2-|\mathbb E\overline{KV}V|^2)
 \le\tfrac12\mathbb E|(K-1/3)V|^2\mathbb E|V|^2\le 2M^2/45 .
$$

For $t_0>0$ weight the squared imaginary part in $L(A)^2$ by $\min(1,t_0s_A/|A|^2)$, set to one at zero. For the weighted part use $U=V+W$ and Minkowski. For the complement use Cauchy–Schwarz against $|U|^2$ and
$\mathbb E[(|A|^2-t_0s_A)_+^2]\le 2s_A^2 e^{-t_0}$ by the exponential squared-radius distribution. Since $[|U|^4]\le 2g$, this gives
$$
 L(A)^2\le s_A\left[(\sqrt{t_0y}+\sqrt{u_A})^2+
                    2\sqrt g\, e^{-t_0/2}\right]+o_{\Pr}(1).      \tag{C2}
$$
Direct Cauchy–Schwarz also gives $L(A)^2\le 2s_A\sqrt g+o_{\Pr}(1)$, used for $KV$. Here errors vanish in integrated absolute value in probability on bounded boxes for $g,y$, by §2, also after square roots and finite minima. No independence of $W$ from the Gaussian comparison fields is used.

## 4. Enclosures and receiver gain

[The integer check](certify.py) uses 4096 propagation steps. On each interval take the right endpoint for increasing $M,vz$, and the left for $M^2$ subtracted in (C1). Search for a box $g\le G_*,y\le Y_*$ and evaluate all right sides there at their upper endpoints, taking the best bound among thresholds 1 through 54 in (C2). Accept only when both incoming upper values plus step times upper derivative are **strictly** below the corresponding box ceilings. All entries are scaled by $10^{24}$ with upward products, upper integer square roots, downward subtracted square and the reciprocal of a positive Taylor partial sum bounding the exponential. A first-exit argument controls the whole step. The update of $j$ uses the same box and has no feedback into it. There are finitely many strict box margins independent of $b$, so (C1)–(C2) and induction preserve the bounds up to $o_{\Pr}(1)$ at each step. [A second calculation](replay.py) uses 8192 steps, a different threshold set, directed decimal enclosures, and a separate box construction. Both results are in [the output](checks.txt).

Let $J$ bound $j(1)$ with the vanishing error understood. Multiply the noisy observation by a scalar $a_0\in(0,1)$ before decoding. The exact identity
$$
 [|a_0 U-X|^2]
 =a_0[|U-X|^2]+(1-a_0)[|X|^2]-a_0(1-a_0)[|U|^2]
$$
is used **before** projection to the received band. The mass equals $p+v+o_{\Pr}(1)$ at the output and the reference mass is $p+o_{\Pr}(1)$. Orthogonal projection cannot increase the distortion. The detector noise has normalized energy $\sigma^2+o_{\Pr}(1)$, and its cross term with the optical error has vanishing variance conditionally on bounded normalized error. Thus an upper bound per slot is
$$
 d=a_0 J+(1-a_0)(p-a_0(p+v))+a_0^2\sigma^2.                    \tag{C3}
$$

| $p$ | $v=\sigma^2$ | $a_0$ | Common rounded upper for $J$ | Common rounded upper for $d$ | Strict lower for $\log_2(p/d)$ |
|---|---|---|---|---|---|
| 0.036 | 0.001 | 0.930 | 0.002283962 | 0.003100285 | 3.53 |
| 0.016 | 0.0001 | 0.984 | 0.000226151 | 0.000321880 | 5.63 |

The two columns of rounded uppers are separate upward roundings of the calculated values. The strict margins permit choosing fixed slacks, however small, before taking the block length to infinity. Both scripts clear denominators on the unrounded values. A smaller certificate for the last comparison follows by raising the ratio using the rounded distortion to power 100 and comparing with $2^{353}$ or $2^{563}$.

## 5. Operational interpretation

The reference $X(1)$ is expressed in the orthonormal time basis. Draw independent candidate launches conditional on energy per slot in $[p-\eta,p+\eta]$, $0<\eta<\min(p,P-p)$. This event has probability tending to one. Unitarity and the shell condition bound the density of a competing reference by
$$
 (1+o(1))(\pi p)^{-b}e^{-b(1-\eta/p)} .
$$
A ball of squared radius $b(d+\epsilon)$ in $\mathbb C^b$ has volume at most $(\pi e(d+\epsilon))^b$. The decoder accepts a unique reference in such a ball about the processed output. The true reference misses with probability tending to zero for a fixed small slack, on the circle by (C3), and on the line by §8 of the line proof using the same gain before filtering. A competing reference is independent of the observation under random coding. The union bound therefore gives vanishing average error at every rate strictly below $\log_2(p/d)$ by taking both slacks small. Fix a good deterministic code and expurgate at most half its messages for vanishing maximal error. This proves the asserted reliable rates, with the launch power ceiling applying separately to each retained word.
