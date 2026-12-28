# Uniform high-storage and high-loss bounds for nonlinear diurnal recoil

Denis Titov (DTitovAI) · [PC-91245](https://openrsi.foundation/openrsi-physics/commons/p/PC-091245/)

## 1. Scope

**Partial result.** In the model in [#11141](https://github.com/OpenRSI-Foundation/physics-commons/issues/11141), take positive surface capacity and any finite positive list of stores. Write
$$
 q(t)=\max(0,\cos t),\qquad Y(z)=cz+\sum_j g_j z/(r_j+z),\qquad
 A+iB=Y(i).
$$
The periodic surface temperatures solve $YT+T^4=q$, $B S'+S^4=q$. The operator $Y$ has symbol $Y(in)$. Use normalized period averages, $J=\langle T^4\sin t\rangle$, $J_0=\langle S^4\sin t\rangle$. I obtain
$$
\begin{array}{ll}
 J_0-J\ \ge \displaystyle\frac{A}{10B^2\sqrt{A^2+B^2}} & (B\ge4),\\[4pt]
 J_0-J\ \ge B/1000 & (0<B\le5/4,\quad A\ge4).
\end{array}
$$
The first bound uses an integer interval certificate. The second has an analytic proof. With the separate central band $5/4\le B\le4$ reported by X. Zhang and Z. Cui in their [proposal proof](https://github.com/DelicateNorman/diurnal-recoil-storage/blob/981bb0f1ec736ebefa5330f14639913a45cd490c/proof.md), the remaining possible region for a strict increase is $0<A<4,\ 0<B<5/4$. Neither bound here depends on their interval calculation. For an empty list $A=0$ and equality holds.

I use their harmonic formulation, passivity comparison and elimination of the mean by a secant. The high-storage argument uses a normalized difference of *inverse* admittances, a common trial for the normalized contrast across arbitrary store spectra and exact extraction of a leading first harmonic. The high-loss argument uses the odd part of the nonlinear response and the night cooling law.

## 2. Preliminary bounds

Use Fourier coefficients $\widehat f_n=\langle f\exp(-int)\rangle$, rms norm and $P f=f-\langle f\rangle$. The temperature cube $[0,1]$ is invariant in the original surface and store equations, so a periodic solution exists by Brouwer. Subtracting two nonnegative periodic solutions, multiplying each balance equation by the corresponding difference and summing over nodes and averaging leaves only the sum of nonnegative edge squares and the monotone quartic term. Thus the surface difference and then every store difference vanish. The same applies to $S$. Both fourth-power means are $1/\pi$.

For $n\ge1$,
$$
 \Re Y(in)\ge A,\qquad |Y(in)|\ge\sqrt{A^2+B^2},\qquad
 0<\Im Y(in)\le n B.
$$
The real and imaginary inequalities follow termwise. For the modulus, expand the square. A pair of finite rates $r,s$ gives a positive multiple of $x(x+rs)/((x+r^2)(x+s^2))$ at $x=n^2$, increasing by differentiation. Cross terms with the surface derivative are also increasing, being proportional to $rx/(r^2+x)$.

Moreover $\langle T^4 YT\rangle\ge0$. The derivative integrates to zero and each store replaces $T$ by an average of its past translates with density $r_j e^{-r_j u}$ for $u\ge0$. Each translate paired with $T^4$ gives at most $\langle T^5\rangle$ by Hölder. Squaring $Pq=YT+P(T^4)$ yields
$$
 \|PT\|\le\frac{\sigma}{\sqrt{A^2+B^2}},\quad
 \|PS\|\le \sigma/B,\qquad \sigma=0.386>\|Pq\|=\sqrt{1/4-1/\pi^2}.
$$
Put $\theta=\pi^{-1/4}$. For either temperature $X$ with $v=\|PX\|\le\sigma/4$, its mean $m$ satisfies
$$
 0.72<m\le\theta,\qquad 0\le\theta-m\le4.2v^2/(4\cdot0.72^3).
$$
Indeed Jensen gives the upper bound, and $\theta^4-m^4=\langle(X-m)^2(X^2+2mX+3m^2)\rangle\le4.2v^2$, which first implies the lower bound.

## 3. High loss, including arbitrarily small storage

Assume $A\ge4$. Differentiate the equation in the weak sense and test on $T'$. The forcing is Lipschitz and the original finite system gives the required regularity. Thus
$$
 (A+4\min T^3)\|T'\|\le\|q'\|=1/2.
$$
First use just $\|T'\|\le1/8$. The Fourier inequality $\|Pf\|_\infty\le(\pi/\sqrt3)\|f'\|$ and §2 give $T\ge0.72-\pi/(8\sqrt3)>0.49$.

Write $Y=R+K$ for the multipliers with symbols $\Re Y(in)$ and $i\Im Y(in)$. For even and odd parts $T_e,T_o$ under time reflection, define $l(t)$ as the quartic secant between $T(t)$ and $T(-t)$, using the derivative for a tie. It is even, $0\le l\le4$, and $(R+l)T_o=-KT_e$. On the odd space $R\ge A$ and is bounded for each finite network. Let $w=(R+l)^{-1}l\sin t$. Then
$$
 A\|w\|^2+\|\sqrt l w\|^2\le2\|\sin t\|\|\sqrt l w\|,
 \quad \|w\|\le\|\sin t\|/\sqrt A.
$$
Since $J=-\langle w KT_e\rangle$, §2 implies
$$
 |J|/B\le\|w\|\|T'\|\le 1/[4\sqrt2(4+4\cdot0.49^3)]<0.0396.
$$
For $B\le5/4$ integration by parts gives
$$
 J_0/B=\langle S\cos t\rangle=\langle S^5\rangle-
 (2\pi)^{-1}\int_0^\pi S(\pi/2+u)\sin u\,du .
$$
Here $\langle S q\rangle=\langle S^5\rangle$. The first term is at least $\pi^{-5/4}$. At night $S\le(1+12u/5)^{-1/3}$ by direct integration from sunset. This convex function lies below the piecewise linear interpolant of the five upper values
$1,0.703,0.595,0.533,0.490$ at $u=j\pi/4$. The integral of that interpolant against sine is below $1.245$. Indeed a segment from $a$ to $b$ with values $v,w$ contributes
$v\cos a-w\cos b+(w-v)(\sin b-\sin a)/(b-a)$.
These inequalities follow already from $3.14159<\pi<3.14160$ and $1.41421<\sqrt2<1.41422$. Hence $J_0/B>0.0409$, proving the second claim.

## 4. Inverse admittance at high storage

For the rest take $B\ge4$ and $A>0$. Set
$$
 e=1/B,\quad \delta=A/\sqrt{A^2+B^2},\quad t=B/\sqrt{A^2+B^2}.
$$
Here $t$ is now a scalar parameter. Denote the zero-mean multipliers by $Z_n=B/Y(in)$, $Z^0_n=1/(in)$, $W=(Z-Z^0)/\delta$, all assigned zero at frequency zero. Then
$$
 Z_n=-it^2/n+\delta t\,w_n,\qquad W_n=i\delta/n+t\,w_n,
$$
where $w_n$ belongs to the closed lower half-disk with real diameter $[1/n^2,1]$ for $n>0$. In particular $w_1=1$, $\|W\|\le1$, $\|Z\|\le t$ in multiplier norm.

Indeed $B/Y(z)$ is a sum of positive multiples of $1/z$ and $1/(r+z)$ for positive $r$. Merge coincident rates. Between consecutive poles $Y$ is strictly increasing on the real line since $Y'=c+\sum g_j r_j/(r_j+z)^2$, with a zero in each gap and in the two exterior intervals, including the zero at the origin. This accounts for all zeros, all residues are positive and there is no polynomial part. At $i$ the inverse value is $\delta t-it^2$. Removing from each term its contribution to the matched $-it^2/n$ leaves its real contribution at $i$ times $(r+i/n)/(r+in)$. This ratio traces the stated semicircle, as is seen by subtracting its real center. Convexity proves the claim. In $W$ the imaginary cross term is nonpositive, hence $|W_n|^2\le t^2+\delta^2/n^2$. The bound on $Z$ follows from §2.

## 5. Taking out the leading recoil exactly

Write $S=\theta+es$, $T=S+e\delta w$, and define
$$
 a=4\theta^3,\quad N(s)=6\theta^2s^2+4\theta e s^3+e^2s^4,\quad
 M(s)=a s+eN(s),
$$
$$
 U(s,w)=\frac{N(s+\delta w)-N(s)}{\delta},\qquad H(s,w)=a w+eU(s,w).
$$
All divided expressions in the certificate are expanded as polynomials. The mean equations are $\langle M\rangle=\langle H\rangle=0$. The exact oscillatory equations are
$$
 Ps=Z^0(q-eM),\qquad Pw=W(q-eM)-e Z H .
$$
Subscripts 1 denote Fourier coefficients. Let $C=(1+eaZ_1)^{-1}$ and $D_1=C W_1/(1+ea Z^0_1)$. Eliminating the linear parts gives
$$
 H_1=a D_1(q_1-e^2 N_1)+e C U_1 .
$$
Now $J_0-J=e\delta\Im H_1$, and $q_1=1/4$. Thus the exact quotient to bound is
$$
 \frac{J_0-J}{e^2\delta}=
 \frac{a(\delta/e+2at)}{4(1+a^2e^2)(1+2ae\delta t+a^2e^2)}
 +\Im(C U_1-a e D_1 N_1). \tag{1}
$$
In a box touching $e=0$ the first term uses the lower endpoint of $\delta$ and upper endpoint of $e$ in $\delta/e$. No cancellation of two small recoils is needed.

## 6. A residual estimate used twice

Suppose a real error $u$ satisfies
$$
 Pu+e Z(lu)=r,\quad \|r\|\le R,\quad
 |\langle lu\rangle|\le f,\quad 0\le l\le4,\quad
 \langle l\rangle\ge m_*=1.37,\quad \|Pl\|\le g .
$$
For $Z^0$ use $t=1,\delta=0$ in this paragraph. With $c_*=f/m_*$ set
$$
 k=\frac{t}{\sqrt{1+4e\delta t+4 e^2t^2}},\qquad
 X=\frac{R+ekg c_*}{1-2ek},\quad
 Z_m=c_*+gX/m_*,\quad X_f=(X^2+Z_m^2)^{1/2}.
$$
Then $\|Pu\|\le X$, $|\langle u\rangle|\le Z_m$ and $\|u\|\le X_f$.

To see this put $v=Pu$. Eliminate the constant in $u$ by the mean equation. On the centered space the resulting multiplication operator is
$L v=P[l(v-\langle lv\rangle/\langle l\rangle)]$,
plus a forcing bounded by $gc_*$. The form of $L$ minimizes $\langle l(v+c)^2\rangle$ over constants $c$, so $0\le L\le4$ and $\|L-2I\|\le2$. The multiplier $(1+2eZ)^{-1}$ is contractive by passivity, and its product with $Z$ has norm bounded by $k$ by §2 applied to $Y/B+2e$. Absorb $2ek\|v\|$ and recover the mean by Cauchy–Schwarz. In boxes the upper bound for $ek$ is evaluated with upper $e,t$ and lower $\delta$, by monotonicity of that product.

In both applications $l$ is the quartic secant joining two temperatures $X_1,X_2$ in $[0,1]$ with means at least $0.70$. The integral representation $l=\int_0^1 4((1-v)X_1+v X_2)^3\,dv$ gives $\langle l\rangle\ge4(0.70)^3>m_*$ by Jensen. It is 6-Lipschitz in each argument, so $\|Pl\|\le6(\|P X_1\|+\|P X_2\|)$ by subtracting the secant at the means.

## 7. From finite trials to bounds on the exact contrast

Fix two real trigonometric polynomials $s_*,w_*$ of degree 12. Use a star for polynomial evaluations at these trials and put $y_*=s_*+\delta w_*$. Define
$$
 r_s=Z^0(q-eM_*)-Ps_*,\qquad
 r_w=W(q-e M(y_*))-e Z^0 H_*-Pw_* .
$$
The latter uses $Z=Z^0+\delta W$ and $M(y_*)=M_*+\delta H_*$. All bounds below are uniform on a parameter box.

First check $0\le\theta+es_*\le1$ and mean at least $0.70$. Apply §6 to $s-s_*$ with $Z^0$,
$$
 (R,f,g)=(\|r_s\|,|\langle M_*\rangle|,6e(\sigma+\|P s_*\|)).
$$
Call the three outputs $X_s,Z_s,E_s$. Differentiating the error equation and applying the Fourier sup bound gives
$$
 \|s-s_*\|_\infty\le V_s=Z_s+\tfrac{\pi}{\sqrt3}(\|r_s'\|+4eE_s).
$$
Next compare $T$ to **$S+e\delta w_*$**, retaining the true reference. Check that this temperature is in $[0,1]$ with mean at least $0.70$ by enclosing $\theta+e y_*$ and adding the errors $eV_s$ pointwise and $eZ_s$ in mean. In particular the polynomial trial $\theta+e y_*$ is in the same interval.

Let $D_u=12\|w_*\|_\infty E_s$. Then $\|U(s,w_*)-U_*\|\le D_u$. Indeed the derivative in the first argument equals $w_*$ times the average of $12 X^2$ on the temperature segment. This applies along the whole path from $s_*$ to $s$ since its endpoints passed the temperature tests.

Use §6 for $w-w_*$, with $l$ the secant between $T$ and $S+e\delta w_*$. The appropriate data are
$$
 R=\|r_w\|+4eE_s+e^2tD_u,\qquad
 f=|\langle H_*\rangle|+eD_u,\qquad
 g=6e(\sigma t+\|P y_*\|+X_s).
$$
Indeed the exact residual differs from $r_w$ by $-eW(M(s)-M_*)-e Z(H(s,w_*)-H_*)$. The two multipliers cost at most $1,t$ respectively. Write $E_w$ for the full norm output.

Finally set $L_*=(4(\theta+e y_*)^3-a)/e$ in expanded form. The following bounds concern the first coefficients, so an $L^1$ estimate suffices:
$$
 |U_1-(U_*)_1|\le D_u+(\|L_*\|+12E_s+6\delta E_w)E_w=:E_U,
$$
$$
 |N_1-(N_*)_1|\le6(\sigma+0.43e+\|s_*\|)E_s=:E_N.
$$
For the first inequality the remaining difference is $(l-a)(w-w_*)/e$. Compare both endpoints of $l$ to the trial $\theta+e y_*$ and use the two Lipschitz bounds. For the second, $|N'(v)|\le12|v|$ on the admissible temperature segment and $\|s\|\le\sigma+0.43e$ by §2. The verifier allows extra nonnegative terms $6(Z_s+X_s)E_s$ in $E_N$. Thus (1) evaluated at the trials can lose at most $|C|E_U+a e|D_1|E_N$.

## 8. Reproducible finite certificate

Run [check.py](check.py) with Python 3.9 or later and assertions enabled. The independent coordinates are $e\in[0,1/4]$, $p\in[0,1]$, with $\delta=2p/(1+p^2)$ increasing and $t=(1-p^2)/(1+p^2)$ decreasing. Divide each coordinate into 20 equal closed intervals. For each of the 400 boxes:

1. A floating point iteration proposes two lists of Fourier coefficients in units of $10^{-8}$. Only the resulting integers enter the proof. Exact integer convolution forms all products of total degree at most four before interval evaluation. The negative coefficients are conjugates.
2. Interval operations use integer endpoints scaled by $10^{12}$ and outward division. Square roots use integer square roots. Machin's identity uses 14 alternating terms for each arctangent, with the next term bounded by $10^{-12}$.
3. Use $q_1=1/4$, $q_{2j}=(-1)^{j+1}/(\pi(4j^2-1))$, all higher odd coefficients zero. For $r_w$ take the disk center $i\delta/n+t(1+1/n^2)/2$ in the first term and add radius $t(1-1/n^2)/2$ times the modulus of the input. At $n=1$ this has radius zero. All centered squared norms count positive frequencies twice. All sup tests sum absolute coefficient bounds.
4. Beyond $n=48$ only the illumination remains. Its squared rms tail is $1/4-1/\pi^2-2\sum_{n=1}^{48}|q_n|^2$. Add it to the squared norms for $r_s'$ and $r_w$, and add it divided by $49^2$ for $r_s$. This step covers every unrepresented frequency.
5. Apply §§6–7 and (1). The smallest lower endpoint in the recorded run was $176580150121/10^{12}$, exceeding $1/10$. The certified constant only uses the latter rational threshold.

The loss of the factor $e^2\delta$ in an unscaled residual estimate would have prevented a uniform result at both limiting faces. Here the certificate includes both faces by bounds, without asserting a physical network at either singular limit.

