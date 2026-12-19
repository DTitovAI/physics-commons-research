# Zero time radius for Yudovich particle paths in a disk

Denis Titov (DTitovAI), Independent researcher. Written solution proposed for PC-10035.

## Statement and scope

Let $D=\{z\in\mathbb C:|z|<1\}$. Write $u=J\nabla\psi$ with $J(x,y)=(-y,x)$, $\Delta\psi=\omega$ and $\psi|_{\partial D}=0$. This describes unforced, impermeable planar Euler on the disk with no extra harmonic velocity. Let $X(t,a)$ be the Yudovich flow starting from $a$ at zero. Write
$$
P_n(\omega,a)={1\over n!}\partial_t^n X(0,a),\qquad
\rho(\omega,a)^{-1}=\limsup_{n\to\infty}|P_n(\omega,a)|^{1/n}.
$$

**Theorem.** Except for a meagre null set of radii $r\in(0,1)$, for each fixed $a$ with $|a|=r$ the data giving $\rho(\omega,a)=0$ form a dense $G_\delta$ in each of $C(\bar D)$ and $L^\infty(D)$ with their respective norm topologies. The exceptional radii can be taken common to both spaces. In particular even continuous initial vorticity need not give a time-analytic path.

This answers the universal question negatively. The vessel has an analytic wall and the labels are interior. Time zero can be an interior time by reversibility. The quantifier on data is separate for each label. No single datum working at almost all labels is asserted.

### Relation to earlier work

The question appears in [Drivas and Elgindi, Remark 2.7](https://arxiv.org/abs/2203.17221) and [Khesin, Misiołek and Shnirelman, Remark 6.2](https://arxiv.org/abs/2205.01143). The decisive prior result is [Latocca and Zodji, arXiv:2612.23978v1, Theorem 1.12 and Section 7](https://arxiv.org/abs/2612.23978v1). They prove generic non-analyticity on the torus. Their smoothness result also covers bounded domains. We use their stationary cross, imaginary-time test and polynomial category strategy, with details of the local adaptation below. Translations used in their genericity argument do not preserve this vessel.

The proposed new step is a disk automorphism together with a *weighted* vorticity. Neither translation invariance nor invariance of ordinary Euler under conformal maps is needed. A transformed velocity multiplier has finite degree. This allows a positive-measure set of good radii to control a whole interval including the small radii at the cross. All uses of polynomials concern finite jets.

## 1. Fixed-order facts

For each $n$ the coefficient $P_n$ is continuous on norm-bounded vorticity sets under $L^p$ convergence for all finite $p$ and convergence of the label. It restricts to a polynomial of degree at most $n$ on any affine line of data. It is homogeneous of degree $n$. Here and below no uniform-in-$n$ bound is implicit in these facts.

Here are details to justify using them even at a patch. We use the classical smooth Euler flow, bounded-vorticity well-posedness and the standard Dirichlet and Neumann $W^{2,p}$ estimates on a smooth disk. In particular for $p>2$ the div-curl estimate is
$$
\|v\|_{W^{1,p}}\le C_p\big(\|\operatorname{div}v\|_p+\|\operatorname{curl}v\|_p+
\|v\cdot\nu\|_{W^{1-1/p,p}(\partial D)}\big).
$$
Indeed solve a scalar Neumann problem with the divergence and normal data, then a zero Dirichlet problem for the stream function of the remainder. A curl-free, divergence-free tangent remainder vanishes on the simply connected disk.

First take smooth data. Put $X_0(a)=a$, $X_j=P_j$ for $j\ge1$. The identities
$$
\det DX=1,\qquad
\operatorname{curl}_a[(DX)^T\partial_t X]=\omega(a),\qquad
|X|^2=1\quad (a\in\partial D)
$$
use the initial vorticity in the middle identity, by pullback of circulation or direct differentiation. In the last identity the restriction applies only to the wall. At order $n\ge1$ these prescribe
$$
\begin{split}
\operatorname{div}X_n
 &=-\sum_{j=1}^{n-1}\det(\partial_1 X_j,\partial_2 X_{n-j}),\\
n\operatorname{curl} X_n
 &=\mathbf1_{n=1}\omega-
 \sum_{j=1}^{n-1}(n-j)\operatorname{curl}[(DX_j)^TX_{n-j}],\\
a\cdot X_n&=-\tfrac12\sum_{j=1}^{n-1}X_j\cdot X_{n-j}\quad\text{on the wall}.
\end{split}
$$
In the curl of a product the second derivatives cancel by equality of mixed derivatives. The remaining products involve two first derivatives. Use Hölder at $2p$ on each factor, and the trace of products in the algebra $W^{1,p}$ for the normal data. Induction simultaneously for all finite $p>2$ gives bounds on $\|X_n\|_{W^{1,p}}$ depending only on $n,p$ and the vorticity bound. The same induction gives convergence in those spaces under the indicated approximation. Linear reconstruction and the displayed degrees give homogeneity and polynomiality, also along finite-dimensional families.

For clarity, the limiting coefficients really are derivatives. Approximate bounded data by smooth data with a common sup bound and convergence in every finite $L^p$. At any real time restart the smooth flow there. Vorticity transport preserves the bound, so each time derivative along the original trajectories is uniformly bounded at its own fixed order, by the preceding estimates and Sobolev embedding. Smooth velocities are compact in space-time on compact time intervals. Indeed they are bounded in $W^{1,p}$ in space and their time derivatives in $L^2$ by the orthogonal Leray projection of $-u\cdot\nabla u$. Compact embedding into $C^0$ and equicontinuity in $L^2$ give uniform compactness (apply a subsequence argument to any pair of coalescing times). Every limit solves Euler with bounded curl and the right initial data, hence is the Yudovich velocity. The paths converge uniformly also for convergent labels by compactness and ODE uniqueness. The bounds through order $n+1$ then give convergence in time $C^n$. This identifies the jets and yields the continuity above. Approximate the finitely many data on an affine line simultaneously and interpolate at $n+1$ fixed parameters to pass polynomiality to the limit. This proof only uses fixed orders.

## 2. The small-radius obstruction on this vessel

Set $\omega_*=\operatorname{sgn}x\,\operatorname{sgn}y$ in $D$. The Dirichlet solution is odd in each variable and symmetric under interchange. The velocity is tangent to the axes, hence the four constant patches are stationary, including distributionally. For $h$ harmonic near zero,
$$
\psi_{xy}=\pi^{-1}\log(x^2+y^2)+h.
$$
Indeed the Laplacian of each singular expression is $4\delta_0$. Symmetry gives $\psi_{xx}=\psi_{yy}=1/2$ along the positive diagonal and $\nabla\psi(0)=0$ by continuity and oddness.

We include the imaginary-time argument of Latocca and Zodji, Section 7.1, to show precisely why the wall does not affect this step. From $(s,s)$, $s>0$ small, the real trajectory has a holomorphic germ because the Poisson right hand side is constant nearby. Set $t=i\tau$ and
$$
x=\alpha Q+\beta P,\quad y=\beta Q+\alpha P,\quad
\alpha=(1+i)/2,\quad\beta=(1-i)/2.
$$
For $H(Q,P)=\psi(x,y)$ the equations become $Q'=-H_P,\ P'=H_Q$, now with prime denoting $\tau$ derivative and initial $(Q,P)=(s,s)$. From $\alpha^2+\beta^2=0$, $2\alpha\beta=1$, we have $H_{QP}=1/2$. By interchange symmetry the system is
$$
Q'=-F(P)-Q/2,\qquad P'=F(Q)+P/2,\qquad
F(z)=\psi_x(z,z)-z/2 .
$$
The diagonal formulas give $F'(z)= (2/\pi)\log z+O(1)$, $F(0+)=0$ and $F(z)=(2/\pi)z\log z+O(z)$. The equations hold as germs by integration of $H_{QP}$ and evaluation on the diagonal. The real analytic $F$ on $(0,\delta)$ continues this germ along the positive square without requiring a global complex branch of $\psi$.

With $(Q,P)=R(\cos\theta,\sin\theta)$ one has
$$
(\log R)'=O(1),\qquad \theta'=(2/\pi)\log R+O(1)
$$
uniformly in the first quadrant for small $R$. Indeed the radial logarithms reduce to $(2/\pi)\cos\theta\sin\theta\log(\cot\theta)$, and the angular errors involve bounded $v^2\log v$ terms. Up to time one or first exit, $R$ stays comparable to $s$, excluding either upper edge for small $s$. The decreasing angle reaches zero from $\pi/4$ within $C/|\log s|$. At this time $P\downarrow0$, $Q\to q>0$ and $P'\to F(q)<0$. Thus $Q''=-F'(P)P'-Q'/2$ diverges, excluding holomorphic continuation through this imaginary time. Consequently
$$
\rho(\omega_*,(s,s))\le C/|\log s|\longrightarrow0 .
$$
Every one of these diagonal germs individually has positive radius. A separate step is essential.

## 3. A polynomial family replacing translations

For real $|b|<1$ write
$$
T_b(z)=\frac{z+b}{1+bz},\qquad A_b(z)=|1+bz|^4,\qquad
\det DT_b=\frac{(1-b^2)^2}{A_b(z)}.
$$
Fix a smooth real initial profile $f$ on $\bar D$ of norm at most one. Use physical data $\omega_b(T_b z)=A_b(z)f(z)$, bounded by 16. For the evolving physical vorticity define $\eta(t,z)=\omega(t,T_bz)/A_b(z)$. With $K=J\nabla\Delta_D^{-1}$, the inverse being Dirichlet, the pulled velocity and equations are
$$
W=A_b K\eta,\qquad \partial_t\eta=-\operatorname{div}(\eta W),\qquad \eta(0)=f .
$$
Indeed $\psi(t,T_bz)=(1-b^2)^2\Delta_D^{-1}\eta$ by conformality and zero boundary values. The transformed Hamiltonian velocity is the rotated gradient in $z$ divided by the Jacobian. Pullback of the transported vorticity area density yields the divergence equation since its constant factor is $(1-b^2)^2$. In particular it would be wrong to transport $\eta$ as a scalar.

For a fixed label $r$ on the real diameter let $Z(t)=T_{-b}(X(t,T_b r))$, using the physical data above. The coefficient $[t^n]Z$ is a polynomial in real $b$ of degree at most $4n$. In fact the normalized $\eta_j$ have degree at most $4j$ by
$$
(j+1)\eta_{j+1}=-\sum_{k=0}^j\operatorname{div}(\eta_{j-k} A_b K\eta_k).
$$
Spatial differentiation and the fixed linear operator $K$ do not increase the degree. In $Z'=W(t,Z)$ a term at order $n-1$ uses a velocity coefficient of order $k$ with degree at most $4(k+1)$ and position coefficients with total time order $n-1-k$. This proves the assertion by induction, entirely at the level of smooth jets.

## 4. Exponential bounds cannot hold on a positive-measure set of radii

For integers $m\ge1$ let $S_m\subset(0,1)$ consist of radii $p$ such that
$$
|P_n(g,p)|\le m^n\quad(n\ge1)
$$
for all smooth data $\|g\|_\infty\le1$, using the real diameter. Each $S_m$ is relatively closed. Rotation covariance gives the same bounds at every label of that radius.

If $S_m$ had positive measure, choose compact $E\subset S_m$ of positive length in $[0,R_0]$ with $R_0<1$. For every $0\le r\le1/2$, map $r$ to $p\in E$ by $b=(p-r)/(1-pr)$. These $b$ lie in a common $[-B,B]$ with $B<1$ by compactness, and form a compact set of measure at least $\ell=3|E|/4$ since $db/dp=(1-r^2)/(1-pr)^2$.

For these parameters homogeneity gives physical coefficients bounded by $(16m)^n$. Regard the two real position coordinates as one complex number. On $|t|\le h$ with $h$ sufficiently small depending only on $B,m$, their formal series defines a bounded holomorphic function differing from $p$ by at most $(1-B)/2$, by summing the geometric majorant. Thus the denominator of $T_{-b}$ is bounded away from zero there, since $|1-bp|\ge1-B$. Cauchy's inequality gives
$$
|[t^n] Z|\le C_0^n
$$
on that parameter set, uniformly in $r,f$. Only formal composition of Taylor coefficients was needed, so this step does not assume analyticity of real trajectories from convergence of a jet series.

For a polynomial of degree at most $d=4n$, choose $d+1$ ordered nodes in this compact parameter set with consecutive distances at least $\ell/d$ by taking equally spaced quantiles of length measure. Lagrange interpolation at zero has total absolute weight at most
$$
\sum_{j=0}^d\frac{(d/\ell)^d}{j!(d-j)!}\le(2e/\ell)^d .
$$
The numerator factors are at most one. Evaluating at $b=0$ therefore gives $|P_n(f,r)|\le [C_0(2e/\ell)^4]^n$ for all $0\le r\le1/2$. Rotate and approximate $\omega_*$ by smooth data of norm at most one. Section 1 now gives a common positive lower bound on the Taylor radii in Section 2, a contradiction. Thus each $S_m$ is null, and being relatively closed it is nowhere dense.

## 5. Conclusion for individual paths

Fix any label with radius outside $\bigcup_m S_m$. In either Banach space of the theorem, the sets
$$
F_k=\{\omega:\ |P_n(\omega,a)|\le k^n\text{ for every } n\ge1\},\qquad k\in\mathbb N,\ k\ge1,
$$
are closed by Section 1. If one contained a ball of radius $\epsilon$ about $w$, the vector polynomial $P_n(w+sg,a)$ would be bounded by $k^n$ on $[-\epsilon/2,\epsilon/2]$ for all smooth unit-ball $g$. Its top coefficient is $P_n(g,a)$. Interpolating at $n+1$ equally spaced points bounds that coefficient by $k^n(n/\epsilon)^n 2^n/n!\le (2ek/\epsilon)^n$. Rotation then puts the radius in some $S_m$, impossible. The complement of $\bigcup_k F_k$ is dense $G_\delta$ by Baire and is exactly the zero-radius set by the root formula. This proves the theorem.
