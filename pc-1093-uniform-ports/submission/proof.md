# Two power channels through a one-mode reference neck with ordinary uniform ports

Denis Titov · Independent researcher · PC-1093

## 1. Claim and layout

At one frequency, for any fixed amplitude threshold $0\le t<1$, the construction below has two singular values above $t$ in **each** transmission block. The homogeneous maximum-index strip of the same internal thickness has only one propagating mode per direction. Thus $C=4>2$. For a power threshold use its square root. The device is a two-mode relay, and the map is specified on the entire propagating port space. It need not operate on a band of frequencies.

Use the same fixed Dirichlet transverse confinement for the two guides. The dividing segment is a cross-section of the straight neck $0<x<L$, $0<y<\pi$ of thickness $d=\pi$. Impose the index below only there. On **both** sides attach ordinary semi-infinite uniform index-2 guides $0<y<W=\pi(1+w^3)$ with a common lower wall, with Dirichlet walls also on the tiny vertical lips. There are no leads of periodic material. The same external geometry may be used for the reference neck. Its mode count concerns the homogeneous guide of thickness $d$, not the exterior guides. All power must cross the neck.

One conservative choice is $w=10^{-40}(1-t)^2$ in the dimensionless formulas below. Take any of the arbitrarily long integer-cell lengths specified in §7. This is an existence example with very fine tuning. It makes no assertion about practical tolerances. Sections 2–5 reproduce and adapt the bulk construction from [our earlier partial answer #354](https://github.com/OpenRSI-Foundation/physics-commons/issues/354), [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/49d41a66544e24df88d7e38af2035990933235b9/pc-1093/proof.md). The new issue is access to the bulk waves from ordinary ports, proved in §§6–11. All estimates hereafter involving the mouths use $w\le10^{-40}$.

## 2. Index profile and the mechanism

Take the electric field perpendicular to the $(x,y)$ plane with time dependence $e^{-i\omega t}$. In the neck the walls $y=0,\pi$ impose the same homogeneous Dirichlet condition in both guides. The scalar equation for the electric field is $(-\partial_x^2-\partial_y^2)\psi=k_0^2 n^2\psi$ with unit relative permeability. Set

$$
0<w\le10^{-6},\quad E=4-w^3/6,\quad k_0=\sqrt E/2,\quad
G=\sqrt{E-1-7w/32},\quad P=2\pi/G .
$$

Thus $\lambda_0=2\pi/k_0$. Common rescaling of all lengths allows another choice of wavelength. Set

$$
V(x,y)=\frac{\pi}{8}(1+\cos Gx)\,{\bf1}_{0<y-\pi/2<w},
\qquad n(x,y)^2=4\left(1-\frac{V(x,y)}E\right).
$$

We have $0\le V\le\pi/4<E$, so the device is a positive scalar dielectric without gain, anisotropy, or nonreciprocity. The walls are the fixed transverse confinement, external to this index design. Nothing can pass around the cut. In the reference strip the real longitudinal wave numbers satisfy $\beta_j^2=E-j^2$ for integers $j\ge1$, so only $j=1$ propagates. The detuning from the second cutoff is small but **strictly positive** in $4-E$. It should not be computed by subtracting two rounded double-precision numbers.

In the periodic guide use $\theta=Gx$ and write $\psi=e^{ikx}f(\theta,y)$ with $2\pi$-periodic $f$. The pencil is

$$
H(k)=(G(-i\partial_\theta)+k)^2-\partial_y^2+V-E .
$$

Use the orthonormal basis $|m,j\rangle=e^{im\theta}\sqrt{2/\pi}\sin(jy)$ with normalized longitudinal measure $d\theta/(2\pi)$. Write $\mathcal P$ for the projection onto

$$
e_1=(|1,1\rangle+|-1,1\rangle)/\sqrt2,\quad
e_2=(|1,1\rangle-|-1,1\rangle)/\sqrt2,\quad e_3=|0,2\rangle ,
$$

and $\mathcal Q=I-\mathcal P$. The layer is next to a node of transverse mode 2. It shifts mode 1 by order $w$, mode 2 by order $w^3$, and couples them at order $w^2$. The last effect enters quadratically divided by the small detuning, so it can change the order-$w$ sign for just one standing combination.

## 3. Exact reduction with a uniform bound on all omitted modes

All estimates below also work for $0<w\le10^{-6}$. Put $D=\mathcal Q H(0)|_{V=0}\mathcal Q$ on the complement. Its diagonal is $m^2G^2+j^2-E$. On the complement its absolute value is at least 2, at least $j^2/2$ and at least $|m|G$. To check this, separate $m=0$ (exclude $j=2$), $|m|=1$ (exclude $j=1$) and $|m|\ge2$, and use $2.99<G^2<3$.

For a transverse function vanishing at the walls, $\|v\|_\infty^2\le\pi\|\partial_y v\|_2^2$ by integration. The layer estimate and the bound on $D$ give

$$
\left\||D|^{-1/2}\mathcal Q V\mathcal Q |D|^{-1/2}\right\|
\le \pi^2 w/2<5w .
$$

For complex $|k|\le w$, the other change in the sandwiched operator has norm at most $2|k|+|k|^2/2$. Consequently the sandwiched $\mathcal Q H(k)\mathcal Q$ differs from $\operatorname{sign}D$ by at most $8w$. Its inverse exists analytically and has norm at most 2. This is an inverse between the associated form spaces, or follows by the bounded Neumann series between $|D|^{-1/2}$ factors. In particular the single negative off-resonant mode is included.

Use the exact Schur complement
$$
S(k)=\mathcal P H(k)\mathcal P-
\mathcal P V\mathcal Q(\mathcal Q H(k)\mathcal Q)^{-1}\mathcal Q V\mathcal P .
$$
Write $v_i=\langle e_i,V e_i\rangle$. By the previous estimate
$\||D|^{-1/2}\mathcal Q V e_i\|^2\le5w v_i$,
using the operator norm of $|D|^{-1/2}\mathcal Q V^{1/2}$. Thus **each** entry of the subtracted term is bounded in modulus by $10w\sqrt{v_i v_j}$. We have $v_1=v_2\le w/4$ and $v_3\le w^3/3$.

The direct three-mode matrix is exactly
$$
\begin{pmatrix}
a&2Gk&c\\
2Gk&a&0\\
c&0&b
\end{pmatrix},
\quad
\begin{aligned}
a&=k^2-7w/32+\tfrac14\int_0^w\cos^2 s\,ds,\\
b&=k^2+w^3/6+\tfrac14\int_0^w\sin^2(2s)\,ds,\\
c&=-\tfrac{1}{4\sqrt2}\int_0^w\cos s\sin(2s)\,ds .
\end{aligned}
$$
In particular, with $d_0=1/32$ and $c_0=1/(4\sqrt2)$,
$$
|a-k^2-d_0w|\le w^3/12,\quad
|b-k^2-w^3/2|\le w^5,\quad |c+c_0w^2|\le w^4 .
$$
For example, use $|\sin z-z|\le |z|^3/6$ and $|1-\cos z|\le z^2/2$ for the real integration variable. The effective matrix is real symmetric for real $k$, since the cosine modulation has real Fourier coefficients. It has Schwarz reflection for complex $k$.

## 4. Two simple crossings

The rescalings below are congruences, multiplying on both sides by the displayed real diagonal. The contour test used twice is elementary. If $\|L^{-1}(S_{\rm scaled}-L)\|_\infty<1$ on the contour for the maximum absolute row sum norm, the straight-line interpolation of the two matrices is nonsingular there. By the argument principle their determinants have the same number of interior zeros with multiplicity. A single zero in a disk symmetric about the real axis is then real and simple. For real endpoints the same interpolation preserves inertia.

### Inner crossing

Put $k=w^{3/2}x$, $x_* =1/\sqrt2$ and take $|x-x_*|\le x_*/2$. Scale by $\operatorname{diag}(w^{-1/2},w^{-1/2},w^{-3/2})$. Compare with
$$
L_i(x)=\begin{pmatrix}
d_0&0&-c_0\\0&d_0&0\\-c_0&0&1/2+x^2
\end{pmatrix}.
$$
The scaled tail correction is bounded by $4w$ per entry. The scaled off-diagonal $2Gk/w$ has modulus at most $4\sqrt w$, since $|x|\le 3/(2\sqrt2)$. The direct remainders in all other entries, including the first two $k^2$ terms, are at most $w$ each. The row error is at most $4\sqrt w+15w$.

The last scalar pivot of $L_i$ is $x^2-1/2$, of modulus at least $3/8$ on the boundary. Inverting by this pivot gives $\|L_i^{-1}\|_\infty<140$ there: the first row is bounded by $32+(4\sqrt2)(1+4\sqrt2)8/3$, and the last by $(1+4\sqrt2)8/3$. The product with the error bound is less than 1. There is exactly one zero
$$
w^{3/2}/(2\sqrt2)< k_i < 3 w^{3/2}/(2\sqrt2).
$$
The number of negative eigenvalues of the reduced matrix drops from one to zero through the crossing.

### Outer crossing

Put $k=w y$, $y_* =1/(64\sqrt3)$ and take $|y-y_*|\le y_*/2$. Scale by $\operatorname{diag}(w^{-1/2},w^{-1/2},w^{-1})$. Now $|y|\le1/64$ and the last diagonal entry differs from $y^2$ by at most $w$ on the disk: the direct shift is $w/2+O(w^3)$ bounded by $w/2+w^3$, and the tail error at most $10w^2/3$. Therefore its modulus is at least $1/49152-w>1/52000$. Each scaled coupling to that last entry has modulus below $\sqrt w/4$, using $c_0<0.18$ and the scaled tail bound $4w^{3/2}$.

Eliminate this last entry analytically. The two-by-two block before elimination differs in row norm by at most $12w$ from
$$
L_o(y)=\begin{pmatrix}d_0&2\sqrt3\,y\\2\sqrt3\,y&d_0\end{pmatrix}.
$$
Indeed the diagonal direct error is at most $w/4096+w^2/12$, $|G-\sqrt3|<w$, and the two tail errors per row are each at most $4w$. The elimination contributes at most $2\cdot52000w/16=6500w$ per row. On the contour, $|d_0-2\sqrt3\,y|=1/64$ and $|d_0+2\sqrt3\,y|\ge3/64$, giving $\|L_o^{-1}\|_\infty\le128$. Since $128\cdot6512w<1$, exactly one zero satisfies
$$
w/(128\sqrt3)< k_o < 3w/(128\sqrt3).
$$
The remaining pivot is positive on the real interval. The negative count increases from zero to one. The two intervals are disjoint and both lie strictly between zero and $G/2$.

## 5. Flux in the interior

Both roots yield exact solutions by back substitution. For a simple zero of a reduced Hermitian pencil, the derivative in its null direction is nonzero and has the sign of the crossing. This sign is unchanged by the constant congruences and by exact elimination. In fact if $J(k)$ reconstructs the eliminated components, then $S=J^\dagger HJ$ for real $k$ and at a null vector $v$ one has $HJv=0$, so the two terms from differentiating $J$ give zero in $v^\dagger S'v$.

For the Bloch null function $f$,
$$
\langle f,H'(k)f\rangle=2\langle f,(G(-i\partial_\theta)+k) f\rangle .
$$
Half of this expression equals the longitudinal average of $\operatorname{Im}\int_0^\pi\overline\psi\,\partial_x\psi\,dy$, which is proportional to transported time-averaged power by a common positive factor. Its integrand after transverse integration is independent of $x$, by the real scalar wave equation and the walls. Hence $k_i$ carries positive power and $k_o$ negative power. Complex conjugation reverses the current and the Bloch wave number. Two right-going modes are therefore $k_i,-k_o$, and their time reverses are left-going. This also explains why merely counting positive wave numbers would not suffice.

The associated Hermitian flux pairing is
$$
\mathcal J(\psi,\varphi)=\frac1{2i}\int_0^\pi
(\overline\psi\,\partial_x\varphi-\partial_x\overline\psi\,\varphi)\,dy .
$$
It is constant by Green's identity. Advancing a period multiplies it by $\exp(i(k_\varphi-k_\psi)P)$, so modes of distinct multipliers are exactly flux-orthogonal. All four multipliers are distinct. Normalize each mode to absolute power one.

## 6. Uniform estimates at a transverse section

In the straight neck split the field into its first two normalized transverse sines $u$ (identified with their coefficient vector) and the rest $z$. Write the projections as $P_2,Q_2$, distinct from the cell projections. Set $d_x=(u(x),u'(x))$ with the ordinary Euclidean norm. The equations are

$$
 u''+\operatorname{diag}(E-1,E-4)u=P_2 V(u+z),\qquad
 (-\partial_x^2-\partial_y^2-E)z+Q_2 Vz=-Q_2 Vu .
$$

For a real positive weight with $|\omega'|\le\omega/2$ write
$U=\|\omega d_x\|_{L^2_x}$ and $Z=\|\omega(z_x,z_y)\|_{L^2_{x,y}}$. These are norms of the corresponding low and high parts. The following bounds are deliberately loose.

1. At fixed $x$, $|\langle Vf,g\rangle|\le(\pi^2/4)w\|f_y\|\|g_y\|$ by the wall inequality. Hence the low force has norm at most $12w(|u|+\|z_y\|)$, and the high forcing paired with a high test $h$ is bounded by $6w|u|\|h_y\|$.
2. The real part of the high form tested against $\omega^2 z$ is at least $Z^2/3$ if the boundary form at each end is accretive in the high space, or on the whole line. Indeed $\|z\|\le\|z_y\|/3$ sectionwise. The energy subtraction costs at most $4Z^2/9$, the cross term with the derivative of the weight at most $Z^2/6$, and $V\ge0$.
3. The free low Cauchy propagator in either direction over distance $s\ge0$ has norm at most $5(1+s)e^{s/4}$. This follows from the sine and cosine matrix of the first mode and its hyperbolic counterpart with rate $w^{3/2}/\sqrt6$ for the second. Multiplication by $e^{-s/2}$ gives a kernel of $L^1$ norm 100 and $L^2$ norm less than 30.
4. Write $\|f\|_X^2=\sum_{j\ge1}j|f_j|^2$ in the narrow sines, with $X_Q$ its high subspace. At an end $e$ with a unit interval available, $\omega(e)\|z(e)\|_X\le3 Z$. For each sine the minimal unweighted gradient energy with one endpoint prescribed and the other free is $j\tanh(j)$ times squared endpoint value. The weight loses at most $e^{1/2}$ on this interval (here the exponential base is meant).

Consider any combination of the four whole-line Bloch waves and $\omega=\exp(-|x-x_0|/2)$. All integrals converge by bounded cell energies, so one can truncate tests and pass to the limit. Points 1–3, Duhamel's formula on the two half-lines starting at $x_0$ and the convolution inequality give

$$
 Z\le18wU,\qquad U\le100|d_{x_0}|+1200w(U+Z).
$$

Consequently $U\le200|d_{x_0}|$, $Z\le3600w|d_{x_0}|$. In particular, writing $\nu$ for either choice of longitudinal normal at $x_0$,

$$
 \|z(x_0)\|_X\le11000w|d_{x_0}|,\qquad
 \|\partial_\nu z(x_0)\|_{X_Q^*}\le10^6w|d_{x_0}|. \tag{1}
$$

For the conormal, lift a high trace $h$ onto one unit interval by $h_j(1-s)e^{-js}$, where $s$ measures distance into the interval. Its gradient norm is at most $3\|h\|_X$ by direct integration. The weak equation bounds the conormal pairing by $e^{1/2}(2Z+6wU)3\|h\|_X$ using the high Poincaré inequality and point 1. This also specifies the derivative trace at openings with corners.

## 7. A finite recurrent length

Zero low Cauchy data at one section now imply zero whole field on the four-dimensional span. The four distinct multipliers give linear independence, hence the data map on this span is bijective onto $\mathbb C^4$. At $x=0$ denote its matrix by $B$ in the Bloch basis. At $L=NP$ the exact low transfer **on this span** is
$$
 M_N=B\,\operatorname{diag}(e^{ik_r NP})\,B^{-1},\qquad k_r\in\{k_i,-k_i,k_o,-k_o\}.
$$
Choose $L>2$ with $\|M_N-I\|<w^2$. For fixed $w$ this is attained for unbounded integers $N$. For example partition the phase torus into boxes of diameter less than $w^2/(\|B\|\|B^{-1}\|)$ and take differences of indices of visits to the same box. No uniform bound on the condition number as $w\to0$ is required. The resulting bulk field with starting data $d$ has terminal data of norm at most $2|d|$. We have not applied a forward transfer matrix to the infinitely many growing modes.

## 8. Exact exterior condition

Extend a neck trace by zero on the lip by $J$, using normalized wide sines for its new coefficients. Let $U_p$ take the first two coefficients of $J$, and set
$$
 \beta=\operatorname{diag}_{j=1,2}\sqrt{E-(j\pi/W)^2},\quad
 K=J^*\operatorname{diag}(0,0,\{\sqrt{(j\pi/W)^2-E}\}_{j\ge3})J,\quad
 D_p=K-i U_p^*\beta U_p .
$$
There are exactly two open port modes. We have $\|\beta\|\le2$, $\beta_2\ge w^{3/2}$ since $\beta_2^2=4[1-(1+w^3)^{-2}]-w^3/6$. The admittance acts on traces in the form sense. With incident vector $a_e$ at either end in power units, total trace $f_e$ and derivative pointing out of the neck, continuity gives
$$
 \partial_\nu\psi+D_p f_e=-2i U_p^*\sqrt\beta\,a_e,\qquad
 b_e=\sqrt\beta\,U_p f_e-a_e. \tag{2}
$$
Indeed in outward distance the two open terms have coefficients $\beta^{-1/2}(e^{-i\beta s}a_e+e^{i\beta s}b_e)$, and all others decay exponentially. This normalization drops one common physical power factor.

Here and below blocks $P,Q$ mean low and high at the narrow section. Put $\delta=w^3$. The following bounds hold in the Euclidean low norm and high $X_Q$ norm (duals on the form output):
$$
 \|U_{p,P}-I\|,\ \|U_{p,Q}\|\le100\delta,\quad
 \|D_{p,QQ}\|\le3,\quad \operatorname{Re} D_{p,QQ}\ge0,
$$
$$
 \|D_{p,PP}+i\beta\|\le10^4\delta,\qquad
 \|D_{p,PQ}\|,\ \|D_{p,QP}\|\le200\sqrt\delta .\tag{3}
$$
To see this, the first two wide sines restricted to the narrow interval differ from the narrow sines by $O(\delta)$ in $L^2$, directly by differentiating the normalization and argument in the width ratio. Their differences and first derivative differences there are bounded pointwise by $20\delta$ per sine for $1\le W/\pi\le1+\delta$. On the lip the wide derivatives have modulus at most 2. Thus a unit combination of zero-extended low sines differs from its wide counterpart by at most $80\sqrt\delta$ in derivative norm on the wide interval. The zero extensions are continuous at the lip. The closed part $K$ on such a combination has quadratic form at most $6400\delta$, since the closed weights are bounded by the squared transverse frequencies. On general traces $0\le K\le I$ in the $X$ form norm: extend each narrow coefficient into a half-strip by $e^{-js}$, then extend by zero in width. This trial extension has gradient energy $\|f\|_X^2$, an upper bound for the minimum in the wide half-strip, which has weights $j\pi/W$. Cauchy–Schwarz for $K$ and $\|U_p\|_{L^2\to\mathbb C^2}\le1$ give (3). This argument includes the infinitely many exterior evanescent modes.
## 9. End corrections uniform in the length

Start from the bulk field of §7 and write $a=(a_l,a_r)$, $S=|d|+|a|$. At either end let $g$ be the missing right side of the **high** projection of (2) after inserting the bulk field. By (1), (3), $\|\sqrt\beta\|\le2$ and the terminal bound, $\|g\|_{X_Q^*}\le 3\cdot10^6 w S$ at each end.

Construct a correction for the left residual alone, with zero right high residual. Use $\omega=e^{x/2}$. Denote its parts by $p,z$ and let $U,Z$ be their weighted norms as in §6, with $U_\infty=\sup_x\omega|(p,p')|$. Prescribe zero data $(p,p')$ at the **right** end. The correction must solve the interior equations of §6 and
$$
 \partial_\nu z+D_{p,QQ}z=g_e-D_{p,QP}p,\qquad (g_l,g_r)=(g,0)
$$
at the two ends. Here subscripts on $D_p$ continue to denote the port admittance.

For given $z$ solve the low equation backwards, including its own potential. The Volterra formula has the damped kernel of §6 because the source is farther to the right. Thus $U+U_\infty\le(100+30)12w(U+Z)$, giving $U+U_\infty\le4000w Z$. This also gives existence by contraction, or by ordinary forced evolution. With $p$ now fixed solve the high equation in the high $H^1$ space with wall condition, using the displayed Robin data. The unweighted form is bounded and coercive by §6 and (3), so the weak solution exists uniquely. Testing with $\omega^2 z_{\rm new}$ is legitimate on each finite segment. By the endpoint trace bound, with $\omega(0)=1$,
$$
 Z_{\rm new}\le 9\|g\|+18wU+3600 w^{3/2}U_\infty .
$$
The last constant includes both ends. Differences have the same bounds without $g$, so the composition is a strict contraction with factor at most $4000w(18w+3600w^{3/2})<1/2$. At its fixed point $Z\le20\|g\|$. Reverse the construction for the right residual, using $\omega=e^{(L-x)/2}$ and zero low data at the left. Add both corrections. All steps are linear.

This solves the high boundary equations exactly and preserves the interior equation. The sum of the two weighted high norms (each with its own weight) is at most $1.2\cdot10^8 w S$, the sum of weighted low sup norms at most $4.8\cdot10^{11}w^2 S$. The total high trace at either mouth including the bulk contribution is bounded by $4\cdot10^8 w S$. Each correction at distance $r$ from its own mouth carries the additional factor $e^{-r/2}$ in its low data and local high energy norm on intervals starting there and extending inward. In particular the estimates do not include an exponentially growing transfer error.

## 10. Solving the four remaining equations

Write $d=(u_0,v_0)$ for the initial low data of the bulk field. At both ends the total low data differ from $d$ by at most $5\cdot10^{11}w^2 S$ by §§7 and 9. The remaining equations are
$$
 -v_0-i\beta u_0=-2i\sqrt\beta\,a_l+r_l,\qquad
  v_0-i\beta u_0=-2i\sqrt\beta\,a_r+r_r,\quad
 |r_e|\le10^{13} w^2 S .
$$
Indeed the data error costs at most three times the preceding low bound. The low diagonal error costs at most $2\cdot10^4 w^3 S$, high-to-low admittance at most $8\cdot10^{10} w^{5/2} S$, and the incident projection at most $400w^3 S$. These are linear errors valid for any trial data.

Put $h=(\sqrt\beta\,u_0,\beta^{-1/2}v_0)$ and multiply both equations by $\beta^{-1/2}$. Since $|d|\le2w^{-3/4}|h|$, the joint residual is bounded by $\rho(|h|+|a|)$, $\rho=10^{14}\sqrt w$. The ideal coefficient matrix sends $(p,q)$ to $(-q-ip,q-ip)$ and has both singular scales $\sqrt2$. Thus it stays invertible under the perturbation, $|h|\le3|a|$, and
$$
 |h-(a_l+a_r,i(a_l-a_r))|\le4\rho |a|.
$$
Finally, at each end $|\sqrt\beta\,U_p f_e-\sqrt\beta\,u_0|\le 2\cdot10^{12} w^2 S$ by the low and high trace bounds and (3). In power-normalized coordinates the full scattering map satisfies
$$
 \|(b_l,b_r)-(a_r,a_l)\|\le 10^{16}\sqrt w\,|a| <(1-t)|a|\qquad (a\ne0). \tag{4}
$$
This proves existence for every incident pair by a finite linear solve. The outgoing propagating amplitudes are unique even if there were an additional trapped field: the difference is purely outgoing and conservation of real power forces the sum of its two nonnegative outgoing powers to vanish. The weak matching uses arbitrary traces with finite $X$ norm and zero trace on the lips, hence glues the interior and exterior solutions with no interface source. In particular a test across the join restricts to such a trace by the strip trace inequality, and the wide continuations have finite local energy by the extension argument of §8.

## 11. What crosses the cut

On either one-sided input subspace (4) bounds the operator norm difference of transmission from the two-by-two identity by less than $1-t$. Both singular values exceed $t$. At fixed $w$ the lengths can tend to infinity. In the middle the correction gradients on any fixed unit interval vanish exponentially in $L$, uniformly over unit-power inputs. The bulk coefficients stay bounded for this fixed $w$ by §7 and the bound on $h$. Thus the power there is carried, up to a vanishing error, by genuine extended Bloch waves of nonzero flux. There is no direct near-field transfer between the ports. In particular lengths can greatly exceed even the homogeneous second-mode decay length $\sqrt6\,w^{-3/2}$. The homogeneous neck still has one propagating mode per direction at this frequency. The port singular values, not a count of bulk roots in isolation, give the violation.

Two different stronger restrictions would change the question. With uniform **external** guides themselves limited to thickness $d$ and the same ceiling, their incoming dimension already bounds the rank. Also, if one postulates nonpositive flux in the entire closed sector of a *frozen* transverse decomposition for every coherent input at a cut, the comparison follows as in [#354, §6](https://github.com/DTitovAI/physics-commons-research/blob/49d41a66544e24df88d7e38af2035990933235b9/pc-1093/proof.md). Indeed the frozen forward open space has dimension at most one by the index ceiling. A combination killing that coordinate could not transmit positive power under that postulate. Our coupled waves do not meet that extra condition. Closed coefficients of a frozen slice need not decay along the actual periodic medium. The exclusion used here is of direct evanescent transfer, as in the [catalogue question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1093).

## Context

The optical comparison is motivated by [Miller, supplement](https://arxiv.org/pdf/2209.03552) and the [Roadmap on Nonlocality](https://arxiv.org/html/2503.00519v1). Related spectral work includes [Borisov and Pankrashkin on band edges](https://arxiv.org/abs/1211.5786) and [coupled strips](https://arxiv.org/abs/1203.0201). The proposed additional result over our matched-lead solution is the uniform-port matching estimate (4). It concerns the stated scalar confined model. It does not give a general rule for a free-space three-dimensional imaging system or establish priority over all scattering literature.
