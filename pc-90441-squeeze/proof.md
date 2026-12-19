# A uniform photon cost for squeezing the square up to vacuum feasibility

Denis Titov (independent researcher) with OpenAI Codex

## 1. Statement, sources and strategy

Use the definitions in [PC-90441, proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3520). The probe may be entangled with any separable reference. The constraint is the square root of the sum of squared nontrivial displacement expectations, bounded by $\epsilon$. The cost is one plus twice the input signal mean photon number.

**Claim.** The answer is yes. One may take $c=10^{-6}$ in
$$
 C_\epsilon(t)-C_\epsilon(0)\ge c\,m(t)[D_0-\epsilon+m(t)],\quad
 m(t)=\min(t^2,1),\qquad 0\le\epsilon\le D_0.
$$
There is no assertion of sharpness. This is a proposed proof for independent checking. Its numerical premises about the zero-defect square come from the authors' prior work.

* [ZC1, square at zero and small tolerance, Sections 5–8](https://github.com/DelicateNorman/wilson-tolerance/blob/d54afc7e56add29b44ffe93afe1c38f0cc139fec/submission/proof.md) and [rational trial data](https://github.com/DelicateNorman/wilson-tolerance/blob/d54afc7e56add29b44ffe93afe1c38f0cc139fec/submission/trial.json), from [#3478](https://github.com/OpenRSI-Foundation/physics-commons/issues/3478).
* [ZC2, supporting note to #3520](https://github.com/DelicateNorman/square-vacuum-threshold/blob/a9760fd339ed99d7fc4c78de9a7d5b20cc43d994/submission/proof.md). We use the common feasible set, intensity bound and square duality of Sections 2–4, and the wide-rectangle estimate in Section 13. We give the needed arguments below. The question left in Section 14 includes both intermediate budgets and arbitrarily small squeezes.

Our step is to keep the *same* square potential in an unnormalized tilted oscillator, while translating the square ground vector by the **exact change of vacuum** with zeroth Hermite coefficient fixed. The scalar gain then has no zeroth-order error. To control the remaining linear-in-squeeze residual we first localize every square potential direction by a secant between the two endpoint vectors. A two-sector Schur estimate retains the order of the gain even when the square potential approaches zero. An independent vacuum test handles the quartic scale.

## 2. Common representation and square optimum

For a purification use $q_{\rm pos}=\sqrt{\pi e^t}\,f$ in signal position space with the unitary Jacobian factor. The displacement by $\sqrt{2\pi}(j e^{t/2}+i k e^{-t/2})$ acts as $D_{jk}z(f)=e^{2\pi i kf}z(f-2j)$, since the midpoint phase is one. Set
$$
 H=\pi f^2-\partial_f^2/\pi,\quad L=\pi f^2+\partial_f^2/\pi,
 \quad s=\tanh t,\quad q=\sqrt{1-s^2},\quad H_t=(H+sL)/q .
$$
The cost is the expectation of $H_t$. The scaled Fourier unitary interchanges the axes, so take $t\ge0$. In the normalized Hermite basis $h_n$, $Hh_n=(1+2n)h_n$ and $L_{n,n+2}=\sqrt{(n+1)(n+2)}$ with its transpose as the only other entries. Write $h=h_0$ and $K=H-1$.

For clarity, $Zz$ denotes the two components $\sum_{\ell\equiv r\ (2)} z(x+\ell)e^{\pi i\ell y}$, $r=0,1$, over the unit square. Let $S_z=|Zz|^2$ summing all reference components. Parseval gives unitarity, the characters of $D_{jk}$ are $e^{2\pi i(jy+kx)}$, and the defect for unit $z$ is $\|S_z-1\|_2$. A real torus function acts by multiplication in this representation. For energy $U=\langle H\rangle_z$ of a unit vector,
$$
 \|S_z-1\|_2\le B(U)=(\sqrt{2\pi U}+\pi U/2)^{1/2},\qquad
 \|Zz\|_4\le (1+B(U)^2)^{1/4}. \tag{1}
$$
Indeed the covariant derivatives $\partial_x,\partial_y+i\pi x$ have squared norms summing to $\pi U$. On each periodic coordinate slice the intensity is bounded above by its slice average plus half its total variation. The two bounds each depend on only one coordinate. Their product integrates to at most $(1+a_1)(1+a_2)$ for the two derivative norms, by the product rule and Cauchy. This proves (1) by density, including vector-valued inputs. In particular $L^2$ potentials are infinitesimally form bounded and the perturbed scalar oscillator has compact resolvent.

Here are the input bounds from ZC1. With positive ground overlap there is an order-$0\bmod 4$ real unit vector $w$, $S_w=1$, with
$$
 (H+V_*)w=Ew,\quad E<1.020373,\quad
 A=\|V_*\|_2\in(.4723486642,.4723486644).
$$
$V_*$ is a real symmetric mean-zero potential. It differs by less than $2.1\cdot10^{-11}$ in $L^2$ from the trial potential $P$ of supremum norm below $1.1$. The unit vector $w$ differs in $H$ form norm by less than $3.42\cdot10^{-13}$ from the positive-overlap normalized Hermite trial of ZC1. We cite these endpoint results, including the existence of the exact vector. The accompanying program checks the new consequences, with these premises. All Hermite and torus norms are Hilbert norms unless a subscript specifies otherwise.

For a real mean-zero field $W$ let $\lambda(W)=\inf\operatorname{spec}(H+W)$. Every field gives $C_\epsilon(0)\ge\lambda(W)-\epsilon\|W\|_2$ by applying the scalar form bound in each component. The test $w$ bounds $\lambda$ by $E$. On the ball of radius $A$, the second level is above $1.57$ by (1) on $h^\perp$, where $U\ge3$ and $B(U)/U$ decreases. Thus $w$ is the simple ground state at $V_*$. The maximum of the penalized dual can be taken on this ball by comparison with $V_*$, and exists by weak upper semicontinuity. Average over the two reflections and exchange of coordinates using concavity and the symmetries of the scalar oscillator (conjugation, parity and scaled Fourier transform). For $\epsilon=0$ take $V_*$ itself. For $0<\epsilon<D_0$ the maximizer is nonzero by taking the derivative at zero along $S_h-1$, whose norm is $D_0$. The derivative of $\lambda$ at the maximizer against a bounded mean-zero field is its ground intensity paired with that field, by the simple eigenvalue formula. Stationarity in the full dual problem gives $S_u-1=\epsilon W/\|W\|_2$ for the unit ground vector $u$, so $u$ is feasible and attains the dual bound. Its nonzero overlap with $h$ and simplicity give a real vector fixed by the scaled Fourier transform. Consequently
$$
 W=a\omega,\qquad 0<a\le A,\quad \|\omega\|_2=1,\quad
 \lambda(W)=1+\delta=C_\epsilon(0)+\epsilon a,\quad
 0\le\delta\le\min(.020373,aD_0). \tag{2}
$$
At $\epsilon=D_0$ take $a=\delta=0$, $u=h$. All the preceding dual lower bounds also apply to $H_t$, with its corresponding ground energy. We use the square optimizer only at $t=0$.

## 3. Endpoint estimates and localization of the field

Put
$$
 F=\cos(2\pi x)+\cos(2\pi y),\quad G=2\cos(2\pi x)\cos(2\pi y),
 \quad R=S_h-1,\quad \omega_*=V_*/A .
$$
$F,G$ are orthonormal. Normalize $w$ and $u$ to have coefficient one on $h$, writing the results as $h+z,h+p$. Thus $z,p$ are on orders $4,8,\ldots$. Use $\|v\|_K^2=\langle v,Kv\rangle$ on $h^\perp$ and the corresponding dual norm $\|\cdot\|_{-K}$ there. Define
$$
 Z_0=S_z-\|z\|^2,\quad R_\tau=R-\tau Z_0,\quad n_\tau=R_\tau/\|R_\tau\|_2,\qquad \tau=a/A .
$$
Here $\|\cdot\|$ on windows means the ordinary Hilbert norm. The following loose bounds, uniform for $0\le\tau\le1$, are verified in Section 7 and in check.py:
$$
\begin{gathered}
 .08650<D_0<.08651,\quad \|Zh\|_\infty<1.087,\quad \|Zh_2\|_\infty<1.69,\\
 \|z\|<.046,\quad \|z\|_K/A<.304,\quad
 .0863<\|R_\tau\|_2<.0871,\quad
 \|n_\tau-F\|_2<.046,\quad \|n_\tau-\omega_*\|_2<.108. \tag{3}
\end{gathered}
$$
Here $\|R_{\tau=0}\|_2=D_0$ is the scalar vacuum defect.

**Secant estimate.** For $a>0$,
$$
 \|\omega-F\|_2\le .176,\qquad
 \|p-\tau z\|_K/a\le .044\sqrt{(1-\tau)/\tau}. \tag{4}
$$
To prove this take $v=h+\tau z$. Its nonconstant intensity equals $(1-\tau)R_\tau$, by expanding the square and using $S_{h+z}=\|h+z\|^2$. Its residual for $H+\tau V_*$ at energy $1+\tau(E-1)$ is
$$
 -\tau(1-\tau)(V_*-(E-1))z .
$$
The norm is at most $.052\tau(1-\tau)$ by (3), the bounds on $P$ and $\|Zz\|_\infty\le\sqrt{1+\|z\|^2}+1.087$. The spectrum after the ground state **within orders divisible by four** is above $7.89$, by testing on orders at least four, $P\ge-1.1$ and (1) for $V_*-P$. The Rayleigh quotient at $v$ is below $1.04$. The spectral variance bound (Temple's inequality, from integrating $(\lambda-\lambda_1)(\lambda-\lambda_2)\ge0$ on the spectrum) yields
$$
 \langle v,(H+\tau V_*-\lambda(\tau V_*))v\rangle
 \le .00041\,\tau^2(1-\tau)^2 .
$$
Since the norm penalty is unchanged on this sphere, $\lambda(W)\ge\lambda(\tau V_*)$. Subtract, and use the zero cost of $h+p$ under $H+W-\lambda(W)$ to obtain
$$
\begin{split}
 0&\le\langle \tau z-p,(H+W-\lambda(W))(\tau z-p)\rangle\\
 &\le a(1-\tau)\frac{\|R_\tau\|_2}{2}
  \left(\|n_\tau-\omega_*\|_2^2-\|n_\tau-\omega\|_2^2\right)
  +.00041\,\tau^2(1-\tau)^2. \tag{5}
\end{split}
$$
For $\tau<1$, dropping the left side bounds $\|n_\tau-\omega\|_2^2$ by $.108^2+.00041/(2\cdot.472\cdot.0863)$, proving the first assertion. At $\tau=1$, equality forces $p=z$ and the eigen-equations imply $W=V_*$ since $S_w=1$ and the eigenvalues coincide.

On the positive orders divisible by four the form in (5) is at least $(1-.18\tau)K$ by (1), $U\ge9$, $\|F\|_\infty=2$, the first assertion of (4), and $\delta\le .042\tau$. Now (5) gives the second assertion. Testing the projected square ground equation with $p$ and using $\|W h\|\le1.087a$ also gives
$$
 \frac{\|p\|_K}a\le\frac{.385}{1-.18\tau}. \tag{6}
$$

## 4. Tilted test, with no budget discretization

Assume $0<s\le1/3$ and $a>0$. Take
$$
 T=H+sL-q+W-\delta,\qquad
 h_s=\sum_{k\ge0}(-u_s)^k b_k h_{2k},\quad
 u_s=s/(1+q),\quad b_k=\sqrt{\binom{2k}k}/2^k .
$$
The recurrence of $L$ gives $(H+sL)h_s=q h_s$. This is the squeezed vacuum normalized by $\langle h,h_s\rangle=1$. Let $d=h_s-h$. In the even complement of $h$ write $-$ for orders $2\bmod 4$ and $+$ for positive orders $0\bmod 4$. Denote the projections by subscripts. Here are the additional estimates justified in Section 7:
$$
\begin{gathered}
 \|d\|^2\le .137s^2,\quad
 \|d_+/s^2\|\le .164,\quad \|Z(d_+/s^2)\|_4\le .37,\\
 \|d_-/s\|\le .365,\qquad
 e=d_-/s+h_2/\sqrt8,\quad \|e\|\le .014,\quad \|Ze\|_4\le .040,\\
 \|Lz/A-F h_2/\sqrt8\|_{-K}\le .359,\\
 \langle\omega,S_{h_s}-S_h\rangle\ge .281s^2 .
 \tag{7}
\end{gathered}
$$
Pairings with intensities are on the unit torus. For the even complement,
$$
 \langle y,Ty\rangle\ge
 (1-.20\tau)\|y_-\|_K^2+(1-.18\tau)\|y_+\|_K^2
 -2(.391)\|y_-\|_K\|y_+\|_K. \tag{8}
$$
Indeed the norm of $K^{-1/2}LK^{-1/2}$ compressed to that complement is below $1.173$ by the largest row sum, at order 4, with entries $\sqrt{(n+1)/n}/2$ from $n$ to $n+2$. $W$ preserves the sectors. The $+$ bound was used in (6). For $-$, split off $h_2$. The entries of $K^{-1/2}F K^{-1/2}$ on this line and its complement in the sector have respective lower bounds $.70/4,-2/12$ and off-diagonal norm at most $.90/\sqrt{48}$ (Section 7). Thus this matrix is bounded below by $-.215$. Apply (1) to $\omega-F$ at $U\ge5$ and subtract $\delta\le .042\tau$ to obtain (8). In both sectors the nonnegative term $1-q$ may be dropped. On odd orders $U_s=\langle H+sL\rangle\ge 3q>2.8$ for a unit vector and $U\le1.5 U_s$. The field remainder costs at most $.473\cdot.176 B(1.5 U_s)\le .13 U_s$. Hence $T\ge .87(2.8)-.946-1-.020373>.4$ there, and parity precludes mixing. Also (1) gives
$$
 \|Zy_-\|_4\le .98\|y_-\|_K,\qquad \|Zy_+\|_4\le .78\|y_+\|_K. \tag{9}
$$

Use $V=h_s+p$, with $p$ unchanged from the square. Since $(K+W-\delta)(h+p)=0$, exact expansion yields
$$
\begin{split}
 \langle V,TV\rangle
 &= (1-q)\|p\|^2+\langle W,S_{h_s}-S_h\rangle-\delta\|d\|^2+
 2\Re\langle p,(W-\delta)d_+\rangle,\\
 TV&=(sL+1-q)p+(W-\delta)d. \tag{10}
\end{split}
$$
Here $\langle p,Lp\rangle=0$ by sector and the squared norm of $h_s$ is $1+\|d\|^2$. These identities may be read in form duality.

Write $P_1$ for an upper bound on $\|p\|_K/a$ and define
$$
 J=2.087\cdot .164/\sqrt8+.176\cdot .78\cdot .37 .
$$
The $2.087$ accounts for $F$ and $\delta/a$. Equations (7)–(10), using Holder's inequality for the field remainder, imply
$$
 \langle V,TV\rangle/(as^2)\ge M=.281-.087\cdot .137-2aP_1 J,\qquad
 \|(TV)_+\|_{-K}/(as)\le R_+=.172 P_1/8+J/3.
$$
For the other sector there are two bounds. Put
$$
 B_1=.176(1.69\cdot .354/2+.98\cdot .040).
$$
This controls the $\omega-F$ part on $d_-/s$ by (7), (9), and the supremum estimate for $Zh_2$. We can take either of
$$
\begin{split}
 R_-&=1.173 P_1+2.087\cdot .365/2+B_1,\\
 R_-&=.359+1.173 E_1+.087\cdot.354/2+2.087\cdot .014/2+B_1
\end{split}
$$
as an upper bound on $\|(TV)_-\|_{-K}/(as)$, where $E_1$ bounds $\|p-\tau z\|_K/a$. In the second line use $Lz/A-Fh_2/\sqrt8$ as the reference contribution, leaving the field error, the $\delta$ term on $h_2$, the squeeze error and the secant error.

Let $\mathcal B$ denote the compression of $T$ to the even complement, $r$ the projected $TV$, $b=1-.20\tau$, $c_1=1-.18\tau$, $l=.391$. By (8), completing the square gives
$$
 \frac{\langle r,\mathcal B^{-1}r\rangle}{as^2}\le
 N=a\,\frac{c_1 R_-^2+2lR_-R_++bR_+^2}{bc_1-l^2}.
$$
The following are outward bounds, rounded again for display. Each row covers the whole interval.

| $\tau$ | $P_1$ upper | $R_-$ upper | $R_+$ upper | $M$ lower | $N$ upper |
|---|---:|---:|---:|---:|---:|
| $(0,.2]$ | .400 | .910 | .066 | .256 | .104 |
| $[.2,.5]$ | .392 | .552 | .066 | .237 | .128 |
| $[.5,.8]$ | .348 | .501 | .065 | .223 | .163 |
| $[.8,1]$ | .326 | .475 | .065 | .216 | .199 |

Use (6) and the first $R_-$ in row one. In all other rows take $E_1=.044\sqrt{(1-\tau_{\min})/\tau_{\min}}$, $P_1=.304+E_1$ and the second $R_-$. Use $a\le .473\tau_{\max}$ and evaluate the inverse majorant at $\tau_{\max}$ (its entries are increasing by the two-by-two inverse formula). The program uses the formulas before display rounding. Hence $M-N>.010$.

To record a uniform spectral margin, (8) gives $\mathcal B\ge .409K$ on the complement and $\|\mathcal B^{-1}r\|\le as/(2\cdot .409)$ by the table. Thus $\|V-\mathcal B^{-1}r\|<1.4$. In the decomposition $c_2(V-\mathcal B^{-1}r)+y$ with $y\perp h$ even, the form has no cross term and is bounded below by $.010as^2|c_2|^2+1.6\|y\|^2$. The squared norm is at most $4|c_2|^2+2\|y\|^2$. Including the odd estimate yields $T\ge .002as^2 I$. Apply the dual test $W/q$ at $H_t$ and use (2) to obtain
$$
 C_\epsilon(t)\ge1+\frac{C_\epsilon(0)-1+.002as^2}{q}
 \ge C_\epsilon(0)+.002as^2. \tag{11}
$$

## 5. Quartic corner

Use $d_0=D_0-\epsilon$ and $G_0=R/D_0$ of norm one and supremum norm below $2.1$ (sum the Gaussian Fourier coefficients). The unit tilted vacuum has expectation of $G_0$ at least $D_0+.28s^2$ by Section 7. For $0\le v_0\le .01$ the next level of $H_t+v_0 G_0$ is at least $3-2.1v_0$, the vacuum Rayleigh quotient is at most $1+2.1v_0$, and the variance is at most $(2.1v_0)^2$. Temple's inequality and dual testing therefore give
$$
 C_\epsilon(t)\ge1+v_0(d_0+.28s^2)-9v_0^2 .
$$
At $s=0$ use $v_0=.01d_0$. Since (2) also gives $C_\epsilon(0)\le1+a d_0$, it follows that $a\ge .009d_0$, including the endpoint with $a=0$. If $a\ge .01s^2$ and $s>0$, use (11) and $a\ge .0045(d_0+s^2)$. Otherwise take $v_0=.01s^2$ to get a difference of at least $.0019s^4$ since $a<.01s^2$ and $d_0\le(.01/.009)s^2$. As $t/s\le1.041$ on this interval, either bound implies the claimed constant.

## 6. Wider rectangles

For completeness we recall the argument of ZC2 Section 13. Mix the exact square vector and the vacuum as a signal density to see $C_\epsilon(0)\le 1+.020373 y$ with $y=1-\epsilon/D_0$. Let $t\ge\log\sqrt2$ and suppose a feasible purification has excess cost $\Delta\le D=.020373y+.0001$. With odd probability $p_o$ and probability $r_e$ in the even complement of the tilted vacuum (all tensored with the reference), $2p_o+4r_e\le\Delta$. Consider $\sqrt2\cos(2\pi f)$. Its absolute mean is at most $\epsilon$ by the opposite character pair. Its vacuum mean and standard deviation are $\sqrt2 c_t$ and $1-c_t^2$, where $c_t=e^{-\pi e^{-t}}$. Parity and Cauchy give
$$
 \sqrt2 c_t(1-p_o-r_e)\le \epsilon+2\sqrt{r_e}+\sqrt2(p_o+r_e).
$$
Replace $c_t$ by the smaller $c_*=\exp(-\pi/\sqrt2)$. Maximize the right side after moving the probability terms there, first taking $r_e=(D-2p_o)/4$, then $p_o=0$ since $D<.021$. With $k=\sqrt2(1+c_*)/4$, this yields
$$
 \sqrt2 c_*\le D_0(1-y)+\sqrt D+kD
 \le D_0(1+.0001/.020373)+[4(D_0/.020373-k)]^{-1}<\sqrt2 c_*.
$$
This last comparison maximizes a quadratic in $\sqrt D$. This rules out the specified feasible costs, hence gives at least $.0001$ gap for the infimum. Since $m\le1$, it suffices. The equality at $t=0$ is immediate.

## 7. Reproducible estimates for (3), (7) and (8)

This section gives the bounds and the tail rules used by check.py. Decimal endpoints are finite rationals. The program implements integer-scaled outward intervals, with Machin's formula for $\pi$, square roots by integer square root and exponentials by alternating bounds after division by $1024$ and then raising to power $1024$. Display rounding is never fed back.

### 7.1 Endpoint truncation

Round the first eight nonzero-order coefficients of $z$ at orders $4k$, $1\le k\le8$, using the ratios of trial coordinates to the zeroth coordinate. In units of $10^{-8}$ the vector $z^{(8)}$ is
$$
 (-4074703,-2054834,-368473,-107741,47888,17673,23121,6800).
$$
Each error is below $6\cdot10^{-9}$ by the ZC1 form-distance bound and the trial zeroth normalized coordinate above $.998$. To check the ratio conversion directly use entries indexed $2,4,\ldots,16$ (zero-based) of the array c divided by its entry 0. The energy identity $\|z\|_K^2=(E-1)(1+\|z\|^2)$ first gives $\|z\|^2\le .020373/(8-.020373)$. Subtract the energy of the first eight orders bounded below with the rounding errors and divide by 72 for a bound on the squared norm of the tail. This gives $\|z\|<.046$. Repeat once with that bound to get
$$
 \|z-z^{(8)}\|<.00012,\qquad \|z-z^{(8)}\|_K<.001 .
$$
The program uses the unrounded majorants. The first two orbit coordinates of $V_*$ in $F,G$ differ from $.46895758454752576,.11042868200597542/2$ by at most $2.1\cdot10^{-11}$, by ZC1's coefficient convention. The remaining norm follows by subtraction from $A^2$. Thus the first component of $\omega_*$ is above $.9927$, the second lies between $.1168$ and $.1170$ and the remaining norm is below $.0254$.

### 7.2 Fourier sums and Hermite projections

Write $v=2\pi(j^2+k^2)$, $\alpha=\sqrt{2\pi}(j+ik)$. Factoring the displacement as $e^{-v/2}\exp(\alpha a^\dagger)\exp(-\bar\alpha a)$ gives the vacuum Fourier coefficient $e^{-v/2}$, the coefficient for $h_2$ equal to $e^{-v/2}(1-2v+v^2/2)$, and $\langle h_n,D_{jk}h\rangle=e^{-v/2}\alpha^n/\sqrt{n!}$ in the convention linear in the second slot. Summing absolute coefficients bounds the supremum of each intensity. For $Z_0$ use the exact identity
$$
 Z_0=-R-2\Re[(Zh)^*Zz],
$$
since $S_{h+z}$ is constant. Replacing $z$ on the right by $z^{(8)}$ costs at most $2(1.087)\|z-z^{(8)}\|$ in $L^2$. Thus for nonzero characters use
$$
 -e^{-v/2}\left(1+2\sum_{k'=1}^8 z^{(8)}_{4k'}
             \Re(\alpha^{4k'})/\sqrt{(4k')!}\right).
$$
For clarity on this formula, taking the real part of a torus function averages conjugate opposite coefficients, and for this intensity one can also average the coordinate reflections. In detail, each Fourier coefficient of the real cross term is the average of the two matrix elements with exchanged Hermite orders. Since $4k'$ is even, they are conjugates, giving the real part displayed above.

Use $\max(|j|,|k|)\le8$. Beyond this square the absolute values just used are bounded by $e^{-v/4}$, since $v\ge 162\pi$, $2v^{16}\le e^{v/4}$ there by monotonicity, and the displayed polynomial factors are below $2v^{16}$. Summing $8l e^{-\pi l^2/2}$ over $l\ge9$ costs below $10^{-47}$. By Parseval the first two coordinates of $Z_0$ lie in $(-.0005,.00006)$ and $(.00156,.00216)$. The combined norms of the remainders of $R$ and $Z_0$ after those coordinates are below $.00125$. The coordinates of $R$ are $2e^{-\pi}$ and $2e^{-2\pi}$. Consequently $R_\tau$ has first coordinate between $.0863$ and $.08694$, second between $.00156$ and $.003736$ with remainder norm below $.00125$. Normalization gives (3). For the distance to $F$ use $2(1-1/\sqrt{1+y^2})\le y^2$ with $y$ the transverse norm divided by the first coordinate.

In the minus sector the coordinates of $F h_2$ at $n=2,6,\ldots$ are
$$
 f_n=2e^{-\pi}\sqrt{2/n!}\,(2\pi)^{(n-2)/2}
 \left[\tfrac12 n(n-1)-2\pi n+(2\pi)^2/2\right]
$$
by the same factorization. Its squared norm is $1+\widehat S_{h_2}(2,0)+2\widehat S_{h_2}(1,1)$ by squaring $F$. Thus $f_2>.70$ and the remaining norm is below $.90$. For the residual in (7) sum through order 34 with $z^{(8)}$, subtract the squared $f_n$ already used from the full squared norm and divide the remainder by $8\cdot76$ to bound its squared contribution in the dual norm. Finally add $1.173\|z-z^{(8)}\|_K/A$ to the norm. This gives an upper bound below $.359$.

### 7.3 Squeeze bounds

In the series for $h_s$ one has $u_s/s\le v_0=1/(1+\sqrt{8/9})$ and $u_s\le U_0=v_0/3$. On either parity of $k$ the squared tail ratio is bounded by $g=U_0^4$ as $b_k$ decreases. For first amplitude at most $b$ starting at $k$, the squared norm and $H$ energy are bounded by
$$
 n=b^2/(1-g),\qquad e_H=b^2[(1+4k)/(1-g)+8g/(1-g)^2].
$$
Use $k=2,b=b_2v_0^2$ for $d_+/s^2$, and $k=3,b=b_3v_0 U_0^2$ for the tail of $d_-/s$. For its difference from $-h_2/\sqrt8$, the first amplitude is bounded by $(v_0-1/2)/\sqrt2$. For any such bounds the fourth power of the section $L^4$ norm is at most $n^2+n\sqrt{2\pi n e_H}+\pi n e_H/2$ by (1).

Finally the unit tilted vacuum has Fourier intensities
$$
 r_{jk}(t)=\exp[-\pi(j^2 e^t+k^2 e^{-t})].
$$
Only the symmetric part under exchange matters for the fields tested here. Its $F$ component increases by at least $.29s^2$. Indeed with $y=\cosh t-1\le .061$ the increase is
$$
 2e^{-\pi}\left[e^{-\pi y}\cosh(\pi\sqrt{2y+y^2})-1\right].
$$
Use the cubic Taylor lower bound on the exponential and the degree-four Taylor lower bound on the hyperbolic cosine, both positive. Multiply by $(1+y)^2$ and subtract $.29y(2+y)$. The resulting polynomial has zero constant, positive linear coefficient, and its quadratic coefficient dominates the absolute higher coefficients weighted by $.061^{j-2}$.

Off the axial orbit the norm of the symmetric change is below $.021s^2$. On $|j|=|k|=1$ use $2\pi e^{-2\pi} y$ with $y\le .55s^2$. For the remaining orbits let $b=\pi(j^2+k^2)/\sqrt2$. The first derivatives cancel under exchange, $t^2/(2s^2)\le .55$ and $|r_{jk}''|\le(b^2+b)e^{-b}$ throughout, since the exponent magnitude is at least $b$ and this majorant decreases there. Sum squares through shell 8 as above. Beyond it $.55(b^2+b)e^{-b}\le e^{-b/2}$, giving total tail norm below $10^{-25}$. The change in the $\omega$ pairing is therefore at least
$$
 [ .29(1-.176^2/2)-.176\cdot .021]s^2>.281s^2 .
$$
The pairing at zero is positive by (4) and the coordinates of $R$, so going from unit norm to $h_s$ only increases it. The same calculation with $R/D_0$ gives more than $.28s^2$ for the unit vacuum as used in Section 5. This completes the comparisons.

