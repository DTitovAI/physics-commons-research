# The exact lossy common-parent threshold for all qutrit POVMs above half visibility

Denis Titov · Independent researcher · Physics Commons PC-90342

## 1. Claim and idea

Write $D_p(E)=pE+(1-p)\operatorname{tr}(E)I/d$. In dimension $d=3$, at every $1/2<p<1$, the same Haar parent simulates **every** finite POVM $(E_i)$ with live effects $\eta D_p(E_i)$ and one separate no-click effect $(1-\eta)I$, at
$$
                              \eta=3(1-p)^2.                            \tag{1}
$$
This meets the projective upper bound of [Sekatski, Eq. (16)](https://arxiv.org/abs/2304.08548). The argument for sufficiency works also at $p=1/2$. This is a partial answer to the all-dimensional question. In every dimension the result also covers measurements with a decomposition into blocks of dimension at most three, with a decomposition that may depend on the measurement.

The construction uses the pair planes and tangential second derivatives of [Ruddiman's qutrit isotropic proof](https://github.com/JacobRuddiman/qutrit-iso-steering/blob/4333415b78f376b8a1aca5e74d3bb0162cc62c84/paper/paper.tex) and the smooth-maximum argument of [#2346](https://github.com/OpenRSI-Foundation/physics-commons/issues/2346). Here the cutoff changes with time. In each plane two disjoint caps, with an adjustable tilt of the underlying measure, set the mass and the two distinct components of the required moment. One component cancels a frame-dependent distortion **after integration in time**. The time variable is auxiliary to a support inequality. There is no dynamical assumption on the detector.

## 2. Pair planes

Refine spectrally to $E_i=3p_iP_i$, $P_i=e_i e_i^*$, $p_i>0$ and $\sum p_iP_i=I/3$. Then $\sum p_i=1$. Define the linear maps on Hermitian matrices
$$
 S(M)=3\sum_i p_i\operatorname{tr}(P_iM)P_i,\qquad D=\mathrm{Id}-S .
$$
Both preserve the traceless subspace, $S(I)=I$ and $D(I)=0$. For each unordered nonparallel pair put
$$
 c=|\langle e_i,e_j\rangle|,\quad \pi_{ij}=3p_ip_j(1-c^2),\quad
 \Pi=\text{projector onto the pair plane},\qquad U=I-\Pi=uu^* .
$$
Parallel pairs have zero weight. With sums over pairs containing a fixed $i$ written as sums over $j$,
$$
 \sum_j\pi_{ij}=2p_i,\qquad
 \sum_j\pi_{ij}U=p_i(I-P_i),\qquad
 \sum_j\pi_{ij}P_j=p_i(I-S(P_i)).                                       \tag{2}
$$
Indeed $(1-c^2)U=(1-c^2)I-P_i-P_j+P_iP_j+P_jP_i$ by squaring $P_i-P_j$. Sum using the frame identity. Thus the unordered weights sum to one and $\sum_{i<j}\pi_{ij}U=I/3$.

For $0\le k\le1$ draw a pair with these weights and in its plane use the Haar ray $W=zz^*$ reweighted by the probability density
$$
                  1-k+k(X_i+X_j),\qquad X_i=\operatorname{tr}(P_iW).
$$
Write $\sigma_k$ for this plane mixture, keeping the pair available when assigning labels. Its density within each plane integrates to one. Let $\gamma$ denote Haar probability on rays of the full three-dimensional space.

## 3. The two-cap lemma

For a parameter $1/2\le r<1$ put
$$
 m=1-r,\quad K=m(1+2r)/3,\quad
 k=\min\{1,r/(mr+K)\},\qquad a=r-kmr .
$$
Within each sampled pair we can assign labels $i,j$ of mass $m$ each and give the rest to loss, so that the conditional first moment for label $i$ is
$$
              \frac12\{\Pi+a(P_i+P_j-\Pi)+r(P_i-P_j)\}.                    \tag{3}
$$
Interchange $i,j$ for the other one.

**Proof.** Use orthogonal Bloch coordinates $x,y,z'$ on the unit sphere of the plane. In these coordinates $P_i,P_j$ have vectors $(c,\pm\sqrt{1-c^2},0)$. Thus $P_i+P_j-\Pi=c\sigma_x$ and $P_i-P_j=\sqrt{1-c^2}\,\sigma_y$ in Pauli axes. Haar probability is uniform on this sphere (the power of either coordinate is uniform and the relative phase uniform). The tilted density is $1+kc x$. The desired Bloch means are $(ca,\pm r\sqrt{1-c^2},0)$.

For a uniform cap with pole $n$ and fractional area $w$ write $l=1-w$. Its first moment is $l n$ and its raw second moment is
$$
 \frac{w(1+2l)}3 I_3+l(2l-1)nn^\top .                                   \tag{4}
$$
In fact its axial coordinate is uniform on $[1-2w,1]$.

If $k<1$, take two opposite caps of area $m$ at the two $y$ poles. Under the tilt they each still have mass $m$ and means $(kcK,\pm r,0)$. Here $kK=a$. Exchange the two labels at random with probability $(1-\sqrt{1-c^2})/2$ to obtain (3).

For $k=1$, use poles $(b,\pm\sqrt{1-b^2},0)$ and choose the area $w\le m$ by
$$
                  w(1+c b(1-w))=m .
$$
There is a unique such $w$ in $[0,m]$, continuously depending on $b\in[0,1]$, by monotonicity. The caps are disjoint up to null sets if $b\le1-2w$, since the minimum positive-pole angle to the equator is $\arccos b$. This holds from $b=0$ through the endpoint determined by
$$
                 m=(1-b)(1+c b(1+b)/2)/2 .
$$
The right side decreases from $1/2$ to zero, with derivative $-1/2+c(1-3b^2)/4<0$.

The tilted mean of the positive-pole cap has $x$ component
$$
        \frac{l b+c\{w(1+2l)/3+l(2l-1)b^2\}}{1+c b l}.
$$
At $b=0$ this is $cK\le c r^2$, since $k=1$. At the endpoint it is at least $c r^2$. For the latter inequality set $l=(1+b)/2$, $w=1-l$, $r=l-c b l w$. The numerator of the difference is
$$
             l b+c\{w(1+2l)/3+l b^3\}-c r^2(1+c b l).
$$
Its tensor Bernstein coefficients in $(b,c)$ of degrees $(8,4)$, multiplied by 26880, are
$$
\begin{pmatrix}
0&560&1120&1680&2240\\
1680&1680&1750&1890&2100\\
3840&3180&2640&2235&1980\\
6480&5120&3860&2775&1925\\
9600&7608&5552&3654&2064\\
13200&10800&7930&5070&2520\\
17280&14900&11280&7200&3200\\
21840&20160&15960&10080&3360\\
26880&26880&22400&13440&0
\end{pmatrix}.
$$
Rows index the power of $b$ in $\binom8i b^i(1-b)^{8-i}$ and columns use the analogous degree-four basis in $c$. The identity can be checked by expansion or the rational grid test in the accompanying script. Every term is nonnegative.

Thus some disjoint pair gives $x=c r^2=ca$. The component along the cap pole is at least $l\ge r$, because tilting adds $c b$ times the axial variance divided by $1+c b l$. The $z'$ component vanishes and the $y$ component is nonnegative by disjointness and the pole choice. It is therefore at least $\sqrt{r^2-c^2 r^4}\ge r\sqrt{1-c^2}$. A symmetric random exchange of labels reduces it to the target while preserving the other components. This proves the lemma.

Using (2), the live mass of label $i$ in $\sigma_k$ is $2p_i m$. Its conditional mean, averaged over the incident pairs, is
$$
 I/3+\left(\frac{1+3r}{4}\mathrm{Id}-\frac{kmr}{4}D\right)(P_i-I/3).       \tag{5}
$$
In fact the incident averages of $\Pi$ and $P_j$ are $(I+P_i)/2$ and $(I-S(P_i))/2$, respectively. No symmetry of the frame is needed.
## 4. Angular identity

For a smooth real function $f$ on ray space use its degree-zero extension $f(z)$ on nonzero vectors. At a unit vector let
$$
 \tau_u=\mathrm i u\,\frac{u^*z}{|u^*z|},\qquad
 L_k f=\frac12\sum_{i<j}\pi_{ij}(1-k+k(X_i+X_j))\nabla^2 f[\tau_u,\tau_u].
$$
Use the real Hessian in six coordinates with the tangent frozen. Values at exceptional zero components are immaterial for the full Haar integral. We need
$$
 \gamma(L_k f)=2\gamma(f)-2\sigma_k(f),\qquad
 L_k W=I/3-W+(k/3)D(W),                                                  \tag{6}
$$
where the matrix coordinate on nonzero vectors is $W=zz^*/\|z\|^2$.

For the first identity integrate in a standard circular complex Gaussian. With the pair-plane component fixed, the normal coordinate has uniform phase and independent unit exponential power $s$. Half the tangential Hessian, averaged over that phase, equals the $s$-derivative of the phase average. Indeed the angular second derivative term integrates to zero and the radial term is $\partial_{\sqrt{s}}/(2\sqrt{s})$. Integrating with weight $e^{-s}$ gives the full mean less the mean on the plane. For $k=0$ the Hessian has degree $-2$, with Gaussian radial factor $\mathbb E\|Z\|^{-2}=1/2$. For $k=1$ multiply the Hessian in Gaussian coordinates by $Z^*(P_i+P_j)Z$, independent of the normal coordinate. The product has degree zero. The full term after summation is $2\gamma(f)$ since $\sum\pi_{ij}(X_i+X_j)=2/3$ on the sphere and $\mathbb E\|Z\|^2=3$. On each plane the squared norm has mean two, giving $2\sigma_1(f)$. All Hessians are bounded by a constant times $\|Z\|^{-2}$, integrable here. At fixed nonzero in-plane component the phase-averaged derivative stays bounded at zero by Taylor expansion. Interpolation proves the identity.

For the matrix formula, half the tangential Hessian of the degree-zero coordinate is $U-W$, as is seen on the line $z+h\tau_u$. Its squared norm is $1+h^2$. By (2), $\sum\pi_{ij}(X_i+X_j)U=\sum_i p_i X_i(I-P_i)=(I-S(W))/3$. This gives (6).

## 5. A moving cutoff and exact cancellation

Fix $p\ge1/2$, $p<1$, and let
$$
 r(t)=\tfrac13+(p-\tfrac13)e^t,\qquad
 T=\log\frac{2}{3p-1},\qquad m(t)=1-r(t),\quad 0\le t\le T.
$$
Use the lemma's $k(t)$ with continuous value one at $T$. Put $K(t)=\int_0^t k(s)\,ds/3$ and $A(t)=\exp(K(t)D)$, an operator exponential. For arbitrary Hermitian tests $Y_i$ on live labels take the loss test to be zero, subtracting it from all tests if needed. Define
$$
 q_i(t,W)=\operatorname{tr}\left[Y_i\{I/3+e^{-t}A(t)(W-I/3)\}\right].
$$
These satisfy $\partial_t q_i=L_{k(t)} q_i$ by (6) and commutation of $A(t)$ with $D$. Include $q_0=0$. For $F_\beta=\beta^{-1}\log\sum_{i\ge0}\exp(\beta q_i)$ the Hessian chain rule gives $\partial_t F_\beta\le L_{k(t)}F_\beta$. The extra Hessian term is a positive covariance form, and all operator weights are nonnegative. Therefore
$$
 \frac{d}{dt}\{e^{-2t}\gamma(F_\beta)\}
 \le -2e^{-2t}\sigma_{k(t)}(F_\beta).
$$
Integrate, drop the nonnegative terminal term and let $\beta$ tend to infinity. Uniform convergence of the smooth maximum gives
$$
 \gamma\max_i \operatorname{tr}(Y_i W)
 \ \ge\ \int_0^T 2e^{-2t}\sigma_{k(t)}(\max_i q_i)\,dt.                    \tag{7}
$$
The maximum on the left includes zero. At each time bound the integrand from below with the particular assignment (5), so only its explicit continuous moments need to be integrated. This avoids a measurable choice of the intermediate caps in time.

For label $i$, the integrated mass is $4p_i\int_0^T e^{-2t}m(t)\,dt=3p_i(1-p)^2$. The operator on $p_i(P_i-I/3)$ in the integrated first moment is
$$
             \int_0^T e^{-3t}m A(t)\{(1+3r)\mathrm{Id}-kmrD\}\,dt .
$$
The integrand is exactly
$$
                       -\frac{d}{dt}\{3e^{-3t}m^2 r A(t)\}.
$$
Indeed $r'=r-1/3$, $m'=-r'$ and $A'=kAD/3$. The upper endpoint vanishes. At zero we get $3(1-p)^2p\,\mathrm{Id}$. Thus (7) dominates the sum of the tests against $3p_i(1-p)^2 D_p(P_i)$.

The left side of (7) is the support function for all labelled first moments of the Haar probability, by assignment to a maximizing label with fixed tie rule. The attainable set is convex compact by weak-star compactness of bounded responses summing to one and continuity of the finitely many integrals. Separation realizes the target live moments simultaneously. The remaining probability is loss. Multiplying by three for the common parent $3W\,d\gamma$ gives exactly (1), including the required loss effect by summation. Coarsen the refined labels.

## 6. Larger systems and limits

For a block decomposition into spaces of dimension $b\le3$, refine each effect by blocks and to rank one. At a Haar unit vector $z$, at most one block has projected power $s>p$. Use loss if there is none. In a selected block the normalized projected direction is Haar conditional on $s$. Use the block result at visibility $p/s$, with the qubit case from [#3327](https://github.com/OpenRSI-Foundation/physics-commons/issues/3327) and ordinary scalar responses on a line. For a label $a_i P_i$ in that block the conditional probability and projected direction moment agree with those of $a_i{\bf1}_{|\langle e_i,z\rangle|^2\ge p}$, by the cap mass $(1-p/s)^{b-1}$ and cap mean $D^{(b)}_{p/s}(P_i)$. For a proper block, the conditional full projector averages to $sW_{\rm block}+(1-s)\Pi_{\rm rest}/(d-b)$ by phase and complement symmetry. Hence the full moments agree too. As in (7), one may integrate the conditional support inequalities to avoid selecting responses as functions of $s$. Multiplication by $d$ yields $\eta=d(1-p)^{d-1}$. A full-space block needs no disintegration.

This argument needs a one-dimensional normal to a two-dimensional plane. For general POVMs the remaining region after [#4004](https://github.com/OpenRSI-Foundation/physics-commons/issues/4004) and the qubit and qutrit results includes dimensions 4 through 12 below the sufficient threshold $(d-1)p/(1-p)=12$. No all-dimensional claim is made.
