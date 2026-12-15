# Comparison at a common arbitrary parameter

The [coherent-span theorem](span.md) needs a comparison at *all* $s$, including for pairs with unequal output spectra. Write
$$
 Z_F(s)=\operatorname{Tr}F_1^s F_2^{1-s},\quad 0\le s\le1,\quad F=B,E,
$$
where zeroth powers are support projections. In the closed high-noise intervals of [Theorem 1](proof.md), define
$$
 A=a^2,\quad D=A-b^2,\quad M=1-b^2,\quad L=(1-b)(1+b-2A),\quad
 N_0=2A+b^2-1,\quad d_*=\sqrt{1-b_*^2},
$$
$$
 \zeta=\min(1-2A+Ld_*/M,\ 1/5000).
$$
Here $\zeta>0$ above threshold and $\zeta=0$ at threshold, as shown for $h_0=M(1-2A)+Ld_*$ in [the affinity calculation](affinity.md).

**Lemma.** For every pair of pure qubit letters with $v=1-|\langle u_1|u_2\rangle|^2$,
$$
 Z_B(s)-Z_E(s)\ge \tfrac1{25}\max(\zeta v,v^2/5000). \tag{P1}
$$

## Reduction and the support term

Put $d_i=2\sqrt{\det B_i}$, $x_i=\operatorname{arctanh}\sqrt{1-d_i^2}$ and let $P_i$ be the support of $E_i$. The two nonzero eigenvalues on each side are $\lambda_\pm=(1\pm\tanh x_i)/2$. For $0<s<1$, either output has power
$$
 F_i^s=c_i(s)(F_i+f_i(s)P_{F_i}),\qquad
 c_i(s)=\frac{\lambda_+^s-\lambda_-^s}{\lambda_+-\lambda_-}\ge s,\qquad
 f_i(s)=\frac{d_i}2 R_s(x_i),\qquad R_s(x)=\frac{\sinh((1-s)x)}{\sinh(sx)}.
$$
This follows by two-point interpolation, with $P_{B_i}=I$. The reduction to a common meridian in section 2 of the affinity calculation applies again. The environment state itself is affine in the Bloch vector and its support projection is the Kraus Gram expression with $B_i^{-1}$ inserted. The transverse traceless second harmonic in $P_i$ therefore has the same sign for both letters. Its weights $c_i f_i$ are positive. Hence $Z_E$ is convex and $Z_B$ affine in the relative azimuth cosine, whereas the right side of (P1) is convex.

On a meridian use the variables $u,v$ of the affinity calculation, with $c=u+v-2uv$. Set
$$
 W=(1+b^2-2A)/2,\qquad
 V=\begin{cases}
 b(1-b)^2/[2(1+b)]&\text{BB84},\\
 (1-b)^2/8&\text{two-Pauli},
 \end{cases}
 \qquad p=M(W+Du/2-Vv).
$$
Three trace identities are
$$
\begin{aligned}
 \operatorname{Tr}B_1 B_2-\operatorname{Tr}E_1 E_2&=-N_0 v/2,\\
 1-\operatorname{Tr}P_i E_j&=v L/d_i^2\qquad(i\ne j),\\
 2-\operatorname{Tr}P_1 P_2&=4vp/(d_1^2 d_2^2).
\end{aligned} \tag{P2}
$$
For the first identity expand the Pauli Gram matrices. For the second, the leakage through $I-P_i$ is a positive linear functional of the input state vanishing on letter $i$, hence proportional to its orthogonal probability $v$. Its coefficient is $2\operatorname{Tr}[(I-P_i)\operatorname{diag}(\pi)]$, where $\pi$ lists the Kraus probabilities. Insert $B_i^{-1}=2(I-p_i\cdot\sigma)/d_i^2$ with $p_i$ the output Bloch vector. For the last identity use the same Gram expression twice. Concretely the environment polynomial in section 3 of [affinity.md](affinity.md) is evaluated with $F(j,k)$ replaced by $j^2+2jkc+k^2(u-v)^2$ and multiplied by $4/(d_1^2d_2^2)$. [identity.py](identity.py) checks the three expansions.

For $v>0$ put $X=R_s(x_1)/d_1$, $Y=1/(R_s(x_2)d_2)$. The normalized difference in (P1) is exactly
$$
 \frac{Z_B(s)-Z_E(s)}{v c_1(s)c_2(1-s)}
 =-N_0/2+(L/2)(X+Y)+pXY. \tag{P3}
$$

## Controlling the unequal spectra

We have $x_i\le1.04$ since $\tanh x_i\le\sqrt{3/5}<0.775$. The derivative of $\log R_s(x)$ with respect to $\log\cosh x$ has absolute value at most $5/11$. Indeed $z\coth(zx)$ increases for $0\le z\le1$, with endpoint values $1/x$ and $\coth x$. Consequently the absolute derivative is at most
$$
 (\coth x-1/x)/\tanh x\le 1/3+x^2/9<5/11.
$$
The inequality uses $\tanh x\ge 3x/(3+x^2)$ as in (6) of the affinity calculation. Since $d_i\le\sqrt M$, we get
$$
 XY\ge\frac1{d_1d_2}\left(\frac{\min d_i}{\max d_i}\right)^{5/11}
 \ge\frac1M\left(\frac M{d_1d_2}\right)^{6/11}
 \ge\frac1M(1-Dc/M)^{-6/11}.
$$
The last step uses $d_1d_2\le (d_1^2+d_2^2)/2=M-Dc$.

Here $W-V>0$, so (P3) is bounded below by $-N_0/2+L\sqrt{XY}+pXY$. Using $(1-z)^{-\alpha}\ge1+\alpha z$, then $1/\sqrt M\ge d_*/M$, gives a bilinear lower bound
$$
 H+Du/2-Vv+Kc,\qquad
 H=1-2A+Ld_*/M,\qquad
 K=\left(Ld_*/(2M)+W-V\right)\frac{6D}{11M}.
$$
The corner at the origin is $H$. The other three corners, as well as $W-V$, exceed $1/5000$. For reproducibility [uniform.py](uniform.py) multiplies them by $M^2\le1$ and uses the two rational lower substitutes for $d_*$ and intervals of [verify.py](verify.py). All four expressions become polynomials of degree at most six. The minimum Bernstein coefficients floored in millionths are $(61719,279,36864,20480)$ and $(88455,1081,61503,12913)$. Thus the normalized difference is at least both $\zeta$ and $v/5000$.

For $1/20\le s\le19/20$ we have $c_1(s)c_2(1-s)\ge s(1-s)>1/25$. For $s\le1/20$ use $X\ge (1-s)/s$, by bounding the denominator $\sinh(sx_1)\le s x_1\cosh x_1$. Since $L\ge3/20$ and $N_0\le1$, (P3) gives $(Z_B-Z_E)/v\ge(1-s)[3(1-s)/40-s/2]>1/25$. Interchange the two letters for the other endpoint. Continuity with support projections gives the full closed interval. Identical rays give equality zero.
