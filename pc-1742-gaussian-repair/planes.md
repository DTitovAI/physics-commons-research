# A finite-dimensional complement and a dual qutrit proof

Denis Titov · Independent researcher · [PC-1742](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1742)

The qutrit equality and the pair data below are due to [Jacob Ruddiman](https://github.com/JacobRuddiman/qutrit-iso-steering/blob/4333415b78f376b8a1aca5e74d3bb0162cc62c84/paper/paper.tex). I give a dual proof by applying tangential differentiation to a smooth maximum of tests. It needs neither a jump process nor a limit of its occupation measures. I then change the input dimension in [Ximing Wang's cutoff construction, #828](https://github.com/OpenRSI-Foundation/physics-commons/issues/828). The large-dimensional result in [proof.md](proof.md) stands separately.

## 1. Qutrit input

Use $d=3$ and the same $p_j,P_j,Z,W$ as in [proof.md](proof.md). Define
$$
 D(M)=\sum p_j P_j M P_j,\quad F_i=D(P_i),\quad
 c_{ij}=\operatorname{tr}(P_iP_j),\quad X_i=\operatorname{tr}(P_iW).
$$
For each unordered nonparallel pair let $U=uu^*$ project onto the normal to its plane, and assign weight $\pi_{ij}=3p_i p_j(1-c_{ij})$. Zero-weight pairs can be omitted. With $C_{ij}=(1-c_{ij})U$ (zero in the parallel case),
$$
 C_{ij}=(1-c_{ij})I-P_i-P_j+P_iP_j+P_jP_i,\qquad
 \sum_jp_j C_{ij}=(I-P_i)/3.
$$
The identity follows by squaring $P_i-P_j$. It implies $\sum\pi=1$, $\sum\pi U=I/3$. Pair incidence at $i$ is $2p_i$. Set $v_{ij}=1/4+3(X_i+X_j)/8$, so $\sum\pi v_{ij}=(1+\|Z\|^2)/4$.

On smooth tests in six real coordinates define
$$
 {\cal L}f=-\tfrac18 z\cdot\nabla f+
       \tfrac12\sum_{i<j}\pi_{ij}v_{ij}\,\nabla^2 f[\tau,\tau],
 \qquad \tau=\mathrm i\,u\,\frac{u^*z}{|u^*z|}.
$$
The Hessian uses a frozen unit tangent, with arbitrary definition at $u^*z=0$. Denote expectation for the standard complex Gaussian by $\gamma$, and for its projection onto the pair plane by $\gamma_{ij}$. Then
$$
 \gamma[(1-{\cal L}) f]=\sum_{i<j}\pi_{ij}\gamma_{ij}[v_{ij} f]=:\sigma(f). \tag{P}
$$
Indeed, at fixed in-plane coordinate put $u^* z=r e^{\mathrm i\phi}$. The half Hessian along the circle is $(\partial_r f/r+\partial_{\phi\phi} f/r^2)/2$. Averaging in phase at fixed $r>0$ removes the second term, leaving the derivative of the phase average in $r^2$. Integrating against the unit exponential gives the Gaussian mean minus the value at zero. The tilt is independent of the normal coordinate. The drift integrates to $\gamma[(3-\|Z\|^2)f/4]$. Summing gives (P). The tests below and their first two derivatives have polynomial growth. The phase-averaged radial derivative in $r^2$ stays locally bounded at zero by Taylor expansion, so the cancellation takes place before the radial integration.

Label the probability measure $\sigma$ inside each pair by assigning label $i$ with probability
$$
 (1+\sqrt{1-c_{ij}}\,\operatorname{sgn}(X_i-X_j))/2
$$
and $j$ otherwise. Call the label submeasures $\sigma_i$. Within that plane $P_i-P_j$ has eigenvalues $\pm\sqrt{1-c_{ij}}$ and $P_i+P_j$ has both diagonal entries one in this eigenbasis (its difference from the plane identity anticommutes with $P_i-P_j$). Write $h,k$ for the two independent unit exponential coordinate powers. The sign is $\operatorname{sgn}(h-k)$. Thus each label has probability $1/2$. The unlabelled tilted moment in the plane is $I-U+3(P_i+P_j)/8$ by Gaussian second and fourth moments. The signed tilted moment is diagonal, since the phase-averaged off-diagonal term is proportional to $hk\operatorname{sgn}(h-k)$ and integrates to zero. Its two entries are opposite, with the first
$$
 \tfrac12\mathbb E\big[|h-k|(1/4+3(h+k)/8)\big]=11/16
$$
where the expectation covers the product. Indeed $h/(h+k)$ is uniform independent of $h+k$, whose first two moments are 2 and 6. Consequently the moment conditioned on label $i$ in this pair is
$$
 I-U+\tfrac38(P_i+P_j)+\tfrac{11}{16}(P_i-P_j).
$$
Averaging over $j$ with weights $3p_j(1-c_{ij})/2$ replaces $U$ by $(I-P_i)/2$ and $P_j$ by $(I-3F_i)/2$. Thus $\sigma_i(1)=p_i$ and
$$
 \sigma_i(W)=p_i[11I/32+25 P_i/16+15 F_i/32].                          \tag{Q}
$$

For the matrix coordinate, the same frame identity gives
$$
 {\cal L} W=-W/4+ I/12+(\operatorname{tr}W)I/8-3D(W)/8 .
$$
In fact $\sum\pi_{ij}(X_i+X_j)U=\sum p_i X_i(I-P_i)$.
On constants and real Hermitian quadratic tests, $1-{\cal L}$ is invertible. The linear part of its action on the matrix coordinate is
$M\mapsto5M/4-(\operatorname{tr}M)I/8+3D(M)/8$,
whose Frobenius quadratic form is at least $(5/4-3/8)\|M\|_F^2$, and constants are fixed. For $M_i=7I/12+5P_i/4$, substitution of $M_i$ for $W$ in $(1-{\cal L})W$ gives exactly (Q) divided by $p_i$, using $D(I)=I/3$ and $\operatorname{tr}M_i=3$.

Given arbitrary Hermitian $Y_i$, solve $(1-{\cal L})q_i=\operatorname{tr}(Y_iW)$ in that test space. Then $\sigma_i(q_i)=p_i\operatorname{tr}(Y_i M_i)$. Set $f=\beta^{-1}\log\sum_i e^{\beta q_i}$, $\beta>0$, with softmax weights $s_i$. The Hessian of $f$ dominates the weighted Hessians by a positive covariance matrix, and $f-\sum s_i q_i\le(\log n)/\beta$ for $n$ labels. Hence
$$
 \sum_i p_i\operatorname{tr}(Y_iM_i)
 \le \sigma(f)=\gamma[(1-{\cal L})f]
 \le\gamma\max_i\operatorname{tr}(Y_iW)+(\log n)/\beta .
$$
Let $\beta$ tend to infinity. The right-hand limit is the support function of the achievable labelled moments, by choosing a maximizing label with a fixed tie convention. This body is compact convex by the weak-star argument of [proof.md](proof.md) on the product of response balls with nonnegativity and sum one. Separation gives the desired matrices $p_i M_i$, precisely visibility $5/12$.

## 2. Three-dimensional compression in $d\ge4$

Here and below, all POVMs can use the same continuous parent. In each three-dimensional subspace simulate a POVM at visibility $5/12$. One can first mix over finitely many subspaces and then pass to Haar by a weak limit. More explicitly, approximate the invariant subspace law by discrete laws. For each subspace choose an isometric embedding of the qutrit space. The parent direction in that plane is uniform. Its average law converges to Haar because the integral of any continuous test function over the directions in a plane depends continuously on the plane, using local continuous orthonormal bases. Keep the labels in the weak limit, and disintegrate. This argument avoids selecting response functions jointly in the planes.

For the rank-three projector $Q$ let $X_i=\operatorname{tr}(P_i Q)$. Retain the compressed effects $d p_i QP_iQ$ for $d a X_i\ge1$ with $a=5/12+(7/12)/3=11/18$, supplement by the positive remainder and report that remainder according to $p$. For a finite mixture, the parent density carried by a direction is $d|\psi\rangle\langle\psi|$, so its integral on each plane has the factor $d/3$ times the qutrit normalization. In the limit the retained contribution per unit weight $d p_i$ is
$$
 B_i=\frac d3\mathbb E_Q{\bf1}_{d a X_i\ge1}\big[(5/12)QP_iQ+(7/36)X_iQ\big].
$$
Here $X_i$ has continuous beta law $(3,d-3)$ by normalizing independent complex Gaussian coordinates, so the threshold discontinuity does not affect the weak limit. By covariance $B_i=vP_i+bI$ with common coefficients. The average remainder is scalar since $\sum_i d p_iP_i=I$. Redistributing it fixes the constant term exactly. As $v=(d\operatorname{tr}P_iB_i-\operatorname{tr}B_i)/(d-1)$, this proves
$$
 v_d\ \ge\ \frac{d}{3(d-1)}\mathbb E[X(d a X-1)_+],\qquad X\sim{\rm Beta}(3,d-3).
$$
At $d=4$ it gives $10132057/31624560>112/405$ by direct integration. This is below the projective value $13/36$. The continuous-outcome argument of [proof.md](proof.md) applies again.
