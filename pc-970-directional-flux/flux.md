# Total energy, directional cutoffs and a test for genuine upscale transfer

## Framework

For [PC‑970](https://openrsi.foundation/openrsi-physics/#commons/p/PC-970), use real fields, box-volume-normalized spatial integrals, a rectangular triply periodic domain and Parseval normalization. Set $\theta=b/N$. Write $w=u_3$, $\mathbb P$ for the solenoidal projector, and $f=F\cos(k_f y)e_1$ with $F>0$. With the sign convention for buoyancy used here,
$$
 \partial_t u+\mathbb P(u\cdot\nabla u)=\nu\Delta u+N\mathbb P(e_3\theta)+f,\qquad
 \partial_t\theta+u\cdot\nabla\theta=\nu\Delta\theta-Nw,\qquad \nabla\cdot u=0.
$$
Consider statistically stationary solutions with the energy equality and justified stationary quadratic balances, for example smooth stationary ensembles with the integrability used below. No uniqueness of a stationary law or independence of phases is assumed. Spatially uniform modes may be included. Write $\mathbb E$ for stationary averaging. Let
$$
 U^2=\mathbb E\|u\|_2^2,\quad \epsilon_K=\nu\mathbb E\|\nabla u\|_2^2,\quad
 \epsilon_P=\nu\mathbb E\|\nabla\theta\|_2^2,\quad
 I=\mathbb E(f,u)=\epsilon_K+\epsilon_P>0.
$$
For a Fourier vector $k$ put $h=|k_h|$, $z=|k_3|$, $r=|k|$. The joint kinetic spectrum $E_K$ assigns mass $\mathbb E|u_k|^2/2$ to $(h,z)$, summed over all such vectors, and $E_P$ uses $\theta_k$ in its place. Define the dissipation measure
$$
 D=2\nu r^2(E_K+E_P),\quad D_K=2\nu r^2 E_K,\quad D_P=2\nu r^2 E_P .
$$
It has total mass $I$. Spectral integrals below include atoms and the equality convention at a cutoff matters.

## 1. The complete stationary flux curves given the spectrum

Let $\Pi(A)$ denote mean net outward nonlinear transfer of the sum from a sign-symmetric Fourier set $A$ containing both force modes or neither. Then
$$
 \Pi(A)=I\,{\bf1}_{\{\pm k_f e_2\in A\}}-D(A).                   \tag{1}
$$
Indeed, the definition of outward transfer is the negative nonlinear contribution to the time derivative of energy inside $A$. Sum the two stationary energy equations there. Projection does not alter the scalar product with $u_k$. The two buoyancy conversion terms cancel at **each** frequency. The single forced pair and viscous dissipation give (1). In particular
$$
 \Pi_h(H)= I\,{\bf1}_{H\ge k_f}-D(h\le H),\qquad
 \Pi_z(Z)=D(z>Z),\qquad
 \Pi_r(K)= I\,{\bf1}_{K\ge k_f}-D(r\le K).                       \tag{2}
$$
All cutoffs are nonnegative. The signs $\Pi_h\le0$ below the force and $\Pi_z\ge0$ are mandatory for this sum under the stated hypotheses. Neither sign specifies the size of $\Pi_r$ below the force. Nor does an identity for net flux identify individual triadic paths. With $H<k_f$, $J=-\Pi_h(H)$, and $K\ge H$,
$$
 D(h\le H,r>K)\ge [J-D(r\le K)]_+ .
                                                                    \tag{3}
$$
All the mass on the left has $z>\sqrt{K^2-H^2}$. This measures where the gain in the horizontal set is dissipated. For $H\ge k_f$,
$$
 \Pi_h(H)+\Pi_z(Z)=I+D(h>H,z>Z)-D(h\le H,z\le Z).
$$

## 2. Scales and elementary bounds

Let $k_0$ be the smallest nonzero lattice magnitude, $\lambda=k_f/k_0$, and set
$$
 s=\frac{k_0 U}{N}=k_0 L\,{\rm Fr},\qquad
 R=\frac{\epsilon_K}{\nu N^2}={\rm Re}_b,\qquad
 k_*=\sqrt{\frac{\epsilon_K}{\nu U^2}}=\frac{N}{U}\sqrt R .
$$
All asymptotics keep shape and $\lambda$ fixed. For any $K$,
$$
 D_K(r\le K)\le\epsilon_K(K/k_*)^2.
$$
Thus above the force $\Pi_r(K)\ge\epsilon_K[1-(K/k_*)^2]_+$ without any potential-energy bound. If $A=\mathbb E\|\theta-\langle\theta\rangle_{\rm box}\|_2^2/U^2$ is measured, then
$$
 D(r\le K)/I\le(1+A)(K/k_*)^2\,\epsilon_K/I.                    \tag{4}
$$
For $A=O(1)$, the outward radial flux equals $I(1-o(1))$ between $k_f$ and any $o(k_*)$ cutoff. This extra bound on $A$ does not follow here from the two regime parameters. The next result does not require it.

## 3. A quantitative spectral alternative without an energy-ratio assumption

Write $n=k/k_0$, $p=|n_h|$, $\rho=|n|$. For $\rho\le M$ with $p>0$ put
$$
 e_k=\mathbb P_k e_3/|\mathbb P_k e_3|,\qquad a_k=e_k\cdot u_k,\qquad
 D_W(k)=\nu |k|^2\mathbb E|a_k|^2.
$$
Use $D_P(k)$, etc., for contributions before grouping. Define
$$
 S_M=\left(\sum_{p>0,\,\rho\le M}\rho^6/p^2\right)^{1/2},\quad
 B=\frac{(\mathbb E\|u\|_2^4)^{1/2}}{U^2},\quad
 d=\nu k_0^2/N,\quad \gamma=\epsilon_K/I.
$$
$B$ measures variation of the spatially integrated kinetic energy. It is not pointwise velocity kurtosis. Denote horizontal averaging by a bar, and put
$$
 O(t)=\left\langle \big[-1-\partial_3\bar\theta/N\big]_+\right\rangle_{x_3},
 \qquad C_o=\mathbb E(1+2O(t))^2,\qquad \lambda_z=(2\pi/L_z)/k_0 .
$$
Thus $O$ concerns reversals of the **horizontally averaged** total buoyancy gradient, normalized by $N^2$. Here $L_z$ is the vertical period.

**Theorem.** For every $M\ge1$,
$$
 \sum_{\rho\le M,p>0}\frac{|D_P(k)-D_W(k)|}{I}
 \ \le\ d M^3+
     2 S_M B\,\frac{s^2}{\sqrt R}\sqrt{\gamma(1-\gamma)}
 \ =:\mathcal E_M .                                                \tag{5}
$$
Consequently
$$
 \frac{D(r\le M k_0)}{I}
 \ \le\ 2\gamma\,\frac{M^2s^2}{R}+\mathcal E_M+
     2\lfloor M/\lambda_z\rfloor\,\frac{\gamma C_o}{R}
 \ =:\eta_M .                                                       \tag{6}
$$
The constants may be evaluated directly. In particular
$$
 S_M\le C_{\rm box} M^{7/2}\sqrt{\log(2M)},\qquad
 d\le\frac{\lambda s^3}{\sqrt2(R-\lambda^2s^2)}
 \quad (R>\lambda^2s^2).                                           \tag{7}
$$

**Proof of (5).** For $p>0$, $\omega=N p/\rho$ and $d_k=\nu|k|^2$, the exact Fourier equations are
$$
 \dot a_k=-d_k a_k+\omega\theta_k+A_k,\qquad
 \dot\theta_k=-d_k\theta_k-\omega a_k+C_k .
$$
Here $A_k$ is the $e_k$ component of the projected negative quadratic advection, and $C_k$ is the negative scalar advection. Even on the forced pair $e_k=e_3$, so no external force enters these two equations. Differentiating the real part of $a_k\overline{\theta_k}$ and averaging yields
$$
 \omega\mathbb E(|\theta_k|^2-|a_k|^2)=
 2d_k\Re\mathbb E(a_k\overline{\theta_k})-
 \Re\mathbb E(A_k\overline{\theta_k}+a_k\overline{C_k}).           \tag{8}
$$
Multiply the absolute-value bound by $d_k/\omega$. The first term on the right contributes at most $(d_k/\omega)(D_P(k)+D_W(k))$. Its sum is bounded by $d M^3 I$, since $p\ge1$. Use instantaneous spatial norms $X=\|u\|_2$, $Y=\|\nabla\theta\|_2$. The divergence form of the vector advection and the advective form of the scalar equation give
$$
 |A_k|\le |k| X^2,\qquad |C_k|\le X Y.
$$
The second estimate puts the derivative on the scalar. In Fourier variables this uses $(k-j)\cdot u_{k-j}=0$ to replace $k\cdot u_{k-j}$ by $j\cdot u_{k-j}$. With $\mathcal A=\{\rho\le M,\ p>0\}$, Cauchy–Schwarz now gives
$$
 \sum_{\mathcal A} \frac{\rho^3}{p} ( |A_k|\,|\theta_k|+|a_k|\,|C_k|)
 \le S_M ( X^2 Y + X Y X ).
$$
The expected value of $X^2Y$ is at most $B U^2\sqrt{\epsilon_P/\nu}$. Multiplying by $2d S_M/I$ gives precisely the second term of (5). The same argument holds over individual bands or subsets, with the corresponding sum and maximum in place of $S_M,M^3$. The estimate concerns dissipation-weighted absolute spectral errors. It does not imply relative equipartition in small individual modes.

**Hydrostatic exception.** For $h=0$ and $z>0$, $w_k=0$ and the oscillator argument is unavailable. But $1+\partial_3\bar\theta/N$ has mean one, so its normalized $L^1$ norm is $1+2O(t)$. Its nonzero Fourier coefficients are bounded in modulus by this number. Hence $z^2|\theta_k|^2\le N^2(1+2O(t))^2$. There are $2\lfloor M/\lambda_z\rfloor$ such modes in the ball. Combine this with (5), $D_W\le D_K$ and the elementary kinetic estimate to obtain (6).

**Constants.** Summing over vertical positions first gives $O(M)$ choices for each horizontal vector. The horizontal sum of $p^{-2}$ up to $M$ is $O(\log(2M))$ by dyadic annuli. This proves the first part of (7). For the second, test stationary momentum against $\cos(k_f y)e_1$. The buoyancy and pressure terms vanish and the nonlinear term is bounded by $k_f U^2/2$ since $2|u_1u_2|\le |u|^2$. Therefore
$$
 F/2\le \nu k_f^2 U/\sqrt2+k_f U^2/2,\qquad
 \nu N^2R\le I\le F U/\sqrt2 .
$$
Eliminate $F$ and divide by $N^3/k_0^2$ to obtain (7). This completes the proof.

## 4. Consequences for the two small parameters

In the limit $s\to0$, $R\to\infty$, at fixed $M$, (5)–(7) imply
$$
 \frac{D(r\le M k_0)}I
 \ \lesssim_{M,\lambda,\rm box}\
 \frac{s^2}{R}+\frac{s^3}{R}+\frac{B s^2}{\sqrt R}+\frac{C_o}{R}.
                                                                    \tag{9}
$$
Thus it suffices that $B=o(\sqrt R/s^2)$ and $C_o=o(R)$. These admit growing fluctuations. Conversely, if the inward mean flux through some sphere below the forced shell is at least $j I$ with $j>0$ fixed, apply (6) at $M=\lambda$. Once the elementary and viscous terms total below $j/2$, at least one of
$$
 S_\lambda B\, s^2/\sqrt R \ \ge j/4,\qquad
 2\lfloor\lambda/\lambda_z\rfloor\, C_o/R\ \ge j/4                 \tag{10}
$$
must hold. We used $2\sqrt{\gamma(1-\gamma)}\le1$. One alternative is extreme temporal or ensemble variation of the kinetic energy. The other is a root-mean-square strength of the adverse mean gradient growing at least on the scale $\sqrt R$. When no nonzero vertical axial mode lies **below** the forcing, one can omit that alternative by summing strictly below $\lambda$.

More generally choose $M\ge\lambda$ with $\eta_M=o(1)$. Uniformly through $K\le M k_0$,
$$
 \Pi_r(K)/I={\bf1}_{K\ge k_f}+O(\eta_M).
$$
For $H<k_f$ and any $Z\ge0$ with $H^2+Z^2\le M^2 k_0^2$,
$$
 0\le -\Pi_h(H)-D(h\le H,z>Z)\le I\eta_M,\qquad
 \Pi_z(Z)\ge -\Pi_h(H)-I\eta_M.                                  \tag{11}
$$
For $H\ge k_f$ in the same rectangle, $\Pi_h(H)+\Pi_z(Z)\ge I(1-\eta_M)$. Under bounded $B,C_o$ the admissible ball **grows**. For instance one may take $M=\min(s^{-1/3},R^{1/2})$ once above $\lambda$. This follows term by term, since $M^{7/2}s^2\sqrt{\log(2M)}\to0$ and $M/R\to0$. Under these conditions a persistent horizontal gain below the forced wave number means dissipation at increasingly high vertical wave numbers up to a vanishing error. If the measured energy ratio in (4) is bounded, that simpler bound extends the conclusion to any $o(k_*)$ radius.

These are necessary conditions or conditional leading laws. An imposed stable background alone gives no pointwise monotonicity of the fluctuating mean profile. No bound on $B$ or $C_o$ uniform in the regime has been assumed silently. Smallness here is normalized by input, with no lower bound on the dimensional input across the family.
