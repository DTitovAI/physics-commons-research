# Single-letter comparison

This note proves (4) and (5) of the [main proof](proof.md). Write $A=a^2$, $D=A-b^2$ here. For the upper obstruction take $b\in[1/2,3/5]$, $A=b$ in BB84, or $b\in[1/3,\beta]$, $A=(1+b)^2/4$ in two-Pauli. In both ranges $A\le3/5$, $2A+b^2\ge1$, $D>0$ and $L=(1-b)(1+b-2A)>0$.

For an input Bloch vector $r$ put $p=\operatorname{diag}(a,a,b)r$, $d=\sqrt{1-|p|^2}$. Denote the receiver and environment states by $B_r,E_r$. The Kraus probabilities on $I,X,Y,Z$ in these axes are $o=(1+2a+b)/4,\ l=(1-b)/4,\ l,\ t=(1-2a+b)/4$. Let $A_B,A_E$ be the affinities of the two letter outputs. Write $v=(1-r_1\cdot r_2)/2$.

## 1. The gap between the Chernoff overlap and the receiver affinity

For all $s\in[0,1]$,
$$
 \operatorname{Tr} B_1^s B_2^{1-s}\ge A_B-\tfrac3{20}(d_1-d_2)^2. \tag{6}
$$
Indeed, the eigenvector overlap squares form a two by two doubly stochastic matrix and thus a mixture of the two matchings. In either matching the spectra are Bernoulli probabilities proportional to $\exp(\pm x)$ and $\exp(\pm y)$ with possibly signed parameters. Then $d_1=\operatorname{sech} x,d_2=\operatorname{sech} y$, and $|x|,|y|\le(\log 9)/2<11/10$.

Set $m=(x+y)/2$, $h=(x-y)/2$, $f(z)=\log\cosh z$. The log overlap is $f(z)$ minus its secant through $x,y$ at $z=sx+(1-s)y$. Its curvature is at least $2/5$ throughout the interval. If $h=0$ the estimate is immediate. Otherwise the absolute derivative at $m$ equals
$$
 \left|\tanh m-\frac{\operatorname{artanh}(\tanh m\tanh h)}h\right|
 \le |m|\left(1-\frac{\tanh h}h\right)\le |m|\frac{h^2}{3+h^2}.
$$
The middle term in the difference has the sign of $\tanh m$ and lies in magnitude between $|\tanh m|\tanh(h)/h$ and $|\tanh m|$, by convexity of $\operatorname{artanh}$ on $[0,1)$. For the last inequality differentiate $(3+h^2)\sinh h-3h\cosh h$ for $h\ge0$ and use symmetry.

The log loss from the midpoint is at most the derivative squared divided by twice the curvature lower bound. The overlap loss is no larger since the log overlaps are nonpositive. Use $|d_1-d_2|=2d_1d_2|\sinh m\sinh h|\ge 2(2/5)|mh|$. The coefficient is bounded by $h^2/[8(3+h^2)^2(2/5)^3]<3/20$ throughout this interval, including the zero-loss case. Mixing proves (6).

## 2. Reduction to a meridian

The receiver square root is $((1+d)I+p\cdot\sigma)/(2\sqrt{1+d})$. The environment square root has entries for Pauli labels $i,j$ given by
$$
 \sqrt{E_r}_{ij}=
 \frac{\sqrt{\pi_i\pi_j}}{d\sqrt{1+d}}
 \operatorname{Tr}\!\left(\rho_r\sigma_j[(1+d)I-p\cdot\sigma]\sigma_i\right),\quad
 \rho_r=(I+r\cdot\sigma)/2.
$$
This follows by inserting $B_r^{-1/2}$ between the two Kraus vectors in their Gram matrix. Transposing all Gram matrices in the other convention preserves affinities.

Fix axial coordinates and let $c'$ be the cosine of the relative azimuth. The receiver affinity and $v$ are affine in $c'$. The environment affinity is convex in $c'$. To see the sign directly, write the transverse part of $r$ as $X\in\mathbb R^2$. In the transverse two by two block of the displayed numerator, the only azimuthal harmonic of order two is the real traceless part $-2al(XX^\top-|X|^2I/2)$. All other blocks have order at most one. The trace of the product of the two traceless parts contributes a nonnegative multiple of $(c')^2-1/2$. The other contributions are affine by simultaneous axial rotation and reflection invariance. Reflection follows also by conjugating the Pauli representation, with a fixed sign on the imaginary Pauli label. Thus
$$
 A_B-A_E-\tfrac3{20}(d_1-d_2)^2
$$
is concave in $c'$. To bound it below by $\kappa v$ and by $v^2/200$ it suffices to do so at $c'=\pm1$, since both targets are convex. Degenerate azimuths follow by continuity.

## 3. Polynomial calculation for a meridian

Represent the two input vectors by $(\sin(m\pm h),0,\cos(m\pm h))$. Now set
$$
 u=\sin^2 m,\quad v=\sin^2 h,\quad c=u+v-2uv,\quad w=u(1-u)v(1-v),\quad
 H=1-b^2-Dc,\quad g=(d_1+d_2)/2.
$$
Then $R=d_1d_2=2g^2-H$, $W=(1+d_1)(1+d_2)=1+2g+R$,
$$
 (d_1-d_2)^2=4(H-g^2)=4D^2w/g^2.
$$
Use $C=(1-b^2)(1-2A),\,G=A(A-2b^2+2b-1)$ as in the main proof. Expansion gives
$$
\begin{aligned}
 &R\sqrt W(A_B-A_E)-\tfrac65 R(H-g^2)=v\,U,\\
 U={}&C+Lg+vG
 +u\left[(1-v)D(12b^2-7A)/5-vD(A+b^2-1)\right]\\
 &+\tfrac{12}5D^2u^2(1-v)
 +\left[\tfrac65 H+v(2A+b^2-1)\right]\frac{D^2u(1-u)(1-v)}{g^2}.
\end{aligned} \tag{7}
$$
At $u=0$ this immediately gives (4), also for $0<q<q_*$ since the identity did not use the noise inequalities.

Here are details to reproduce the expansion. Put $p_0=u-v$ and $z_0=1-u-v$, the products of the two transverse and two axial coordinates. The receiver contributes $R(W+Ap_0+b^2 z_0)/2$. For a diagonal numerator entry of the environment, after omitting its Kraus weight, write $j+d+k\sin^2(m\pm h)$. Its product over the two inputs is
$$
 F(j,k)=j^2+2jg+R+2jkc+k^2 p_0^2+k(2gc+4Dw/g).
$$
Thus the environment contributes, with $F(j)=F(j,0)$,
$$
\begin{aligned}
 &o^2 F(1-b,b-a)+l^2[F(1+b,-a-b)+F(1+b,a-b)]+t^2 F(1-b,a+b)\\
 &+2l[o F(1-a)+t F(1+a)]p_0
 +2[ot F(1-b)+l^2 F(1+b)]z_0\\
 &+2[ol(a-b)^2+lt(a+b)^2]p_0 z_0.
\end{aligned}
$$
Subtract and reduce after multiplication by $g^2$ modulo $g^4-Hg^2+D^2w=0$. [identity.py](identity.py) checks these identities symbolically starting from the Pauli matrices.

## 4. Sign with a uniform margin

Since $\sqrt W\le2$, the left side of (7) is at most $R\sqrt W$ times the corrected gap in section 2. Set $d_*=\sqrt{1-b_*^2}$ and $h_0=C+Ld_*$. For each letter
$$
 d_i\ge \sqrt{1-b^2}-\frac{D\sin^2(m\pm h)}{\sqrt{1-b^2}+\sqrt{1-A}}.
$$
The denominator exceeds $7/5$, hence $g\ge d_*-5Dc/7$. In (7) use $H\ge g^2$ and $2A+b^2\ge1$. The last term contributes at least $6D^2u(1-u)(1-v)/5$. Combined with the existing $u^2$ term it leaves a nonnegative quadratic remainder $6D^2u^2(1-v)/5$ which we drop. The result is the bilinear interpolant at $(u,v)$ of the following four lower bounds:
$$
\begin{aligned}
 h_{00}&=h_0,\\
 h_{10}&=h_0+D[(6b^2-A)/5-5L/7],\\
 h_{01}&=h_0+G-5LD/7,\\
 h_{11}&=h_0+b(1-b)(2A-b^2-b).
\end{aligned}
$$
The first is zero at $b_*$ and strictly positive for $b<b_*$. Indeed $h_0/(1-b)$ equals $1-b-2b^2+(1-b)d_*$ for BB84, and for two-Pauli it equals $(1+b)[1-2b-b^2+(1-b)d_*]/2$. The threshold identities in section 3 of the main proof give their endpoint values.

The last three all exceed $1/100$. To check with small rational arithmetic replace $d_*$ by $4/5$ or $839/1000$ respectively, both lower bounds, and use intervals $[1/2,3/5]$ and $[1/3,5437/10000]$. Express the resulting polynomials in $b$ in the degree-six Bernstein basis on each interval. Lower bounds on the minimum coefficient, in order $10,01,11$ and in millionths, are $(47451,20571,57600)$ and $(36193,20254,87314)$. [verify.py](verify.py) recovers every coefficient by rational interpolation at seven evenly spaced points. Nonnegativity and partition of unity of this basis give the claimed bounds.

Thus $U\ge\min(h_0,1/100)$ and $U\ge v/100$. Since $R\sqrt W\le2$, (7) proves both required lower bounds on the corrected gap. The azimuthal reduction and (6) finish (5).
