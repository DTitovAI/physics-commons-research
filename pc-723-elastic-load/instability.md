# Exact criterion for a load-independent response and a nonlinear unstable example

This is an extension of [the global result](proof.md) for the same PC-723 equation. All numbers referring to equations (1)–(12) use that proof. We retain a fixed smooth symmetric strictly positive profile $A$ with $\operatorname{div}A=\nabla p_0$ but **do not assume** (1). The unperturbed solution starting at $I+K A_N$ has zero velocity and $C=I+K e^{-t} A_N$. We study how much the material map at time one changes under a perturbation. Loss of uniform stability has a different meaning from finite-time breakdown.

## 1. Characterization

**Theorem 2.** Fix any nonempty set of dilations of the profile. The following are equivalent.

1. The stiffness condition (1) holds for that set with a common positive gap.
2. The time-one displacement gradient for $C_0=I+K(A_N+R)$ exists and satisfies $\|D(1)\|\le C\|\Pi R\|$ for every $K>0$, every chosen $N$ and every sufficiently small smooth symmetric perturbation in the Wiener norm, with uniform constants.
3. The derivative of the time-one displacement gradient at $R=0$ in directions $J+J^T$ has Wiener operator norm from $J$ bounded uniformly in $K,N$. Here $J$ ranges over smooth gradients of divergence-free velocities.

The implication from 1 to 2 follows by integrating (2). For fixed $K,N$, equations (7)–(8) with $D_t=H$ form an analytic ODE in the Wiener algebra in a neighborhood of $D=\Sigma=0$. In this ODE use the cofactor extension for the solve and the inverse for $G$. For the extension $\operatorname{tr}(H(\operatorname{cof}F)^T)=0$, so the determinant stays one. For fixed $K,N$, small perturbations remain in the neighborhood up to time one by continuous dependence, with a radius allowed here to depend on $K,N$. Equivalently apply the ODE bounds to the smooth local solution and continue by (A4). Thus differentiation at zero is valid. Since $\Pi(J+J^T)=J$, condition 2 implies 3.

For 3 to imply 1, linearize (9) at the equilibrium. The linearized gradient is transverse because the equilibrium gradient is zero. With perturbation direction $J+J^T$ its initial value is $-KJ$. The derivative of $D(1)$ is therefore $-\mathcal B_{K,N}J$, with
$$
 \mathcal B_{K,N}
 =\int_0^{(1-e^{-1})K} (1-s/K)e^{-s\mathcal A_N}\,ds .             \tag{13}
$$
Indeed $s=K(1-e^{-t})$ and the linearized velocity gradient is $-K e^{-2t}e^{-s\mathcal A_N}J$.

The uniform Wiener bound implies a uniform $L^2$ bound for (13). To see this, complexify the real estimate by separating real and imaginary parts, at most doubling its constant. Each projected nonzero Fourier fiber is one dimensional over the complex numbers. In unit bases the column sums of the absolute values are uniformly bounded by testing a single mode. The operator is self-adjoint in $L^2$ by the symmetry of the form (1), so the row sums have the same bound. The Schur test gives the assertion.

For any smooth projected $J$ of $L^2$ norm one put $\gamma=\langle J,\mathcal A_N J\rangle$. Jensen's inequality for its spectral measure gives
$$
 C'\ge\langle J,\mathcal B_{K,N}J\rangle
 \ge\int_0^{(1-e^{-1})K}(1-s/K)e^{-s\gamma}\,ds .
$$
As $K$ increases without bound the last integral increases to infinity for $\gamma\le0$ and to $1/\gamma$ otherwise. Thus $\gamma\ge1/C'$ for every chosen $N$. Density proves 1. This also addresses loss of a uniform gap without a negative eigenvalue.

## 2. A smooth positive equilibrium with negative stiffness

Use a small disk inside a period cell, with polar coordinates $r,\theta$ measured from its center. Take a smooth nonnegative nonzero $\psi$ supported on a thin annulus away from the center. Set
$$
 A=\delta I+\psi(r)e_r e_r^T,\qquad
 p_0(r)=\psi(r)-\int_r^\infty \psi(s)\,ds/s                              \tag{14}
$$
inside the disk and use $\delta I,0$ outside. The pressure is constant near the center. Since $p_0'=\psi'+\psi/r$, (14) is pressure balanced, with a positive floor $\delta$ to be specified.

Use the divergence-free test velocity
$$
 v=u(r)\cos(n\theta)e_r+b(r)\sin(n\theta)e_\theta,\qquad
 b=-(u+r u')/n,\qquad n=2 .
$$
Choose smooth $u$ supported inside the disk away from zero. In the polar orthonormal frame its gradient $J$ has first column $(u'\cos(n\theta),b'\sin(n\theta))^T$ and second column $(-(nu+b)\sin(n\theta)/r,-u'\cos(n\theta))^T$. Put $L=u^2+b^2+2nub$. Then
$$
 \int_0^{2\pi} r\det J\,d\theta
 =\pi[-r(u')^2+(nu+b)b']=\tfrac{\pi}{2} L' .
$$
The pressure term in (1) is $-2p_0\det J$. Integrating it by parts, using $p_0'$, and integrating the $\psi'$ term by parts again yields
$$
 \begin{split}
 \langle J,\mathcal A_1 J\rangle
 &=\delta\|J\|_2^2+
 \pi\int\psi(r)\big[r((u')^2+(b')^2)-L'+L/r\big]\,dr\\
 &=\delta\|J\|_2^2+
 \pi\int\frac{\psi(r)}{r}
 \big[3(ru')^2+(rb'-b-nu)^2-(n^2-1)u^2\big]\,dr.                 \tag{15}
 \end{split}
$$
Fix a radius $R_0$ with room for the annulus. Near $r=R_0$ use $u=1-\tfrac32(r/R_0-1)^2$ and cut it off smoothly outside a larger annulus. At $R_0$, $u=1$, $u'=0$, $b=-1/2$ and $r b'=3/2$. The bracket is $-3$. Choose $\psi$ supported sufficiently close to $R_0$ that the bracket stays below $-2$. One may use $|r/R_0-1|\le 1/100$ as verified in [the rational check](annulus.py). Taking
$$
 0<\delta<\frac{2\pi\int\psi(r)\,dr/r}{\|J\|_2^2}
$$
makes the stiffness negative. The equilibrium itself remains smooth with zero velocity for every load.

## 3. A fixed deformation from an exponentially small perturbation

**Theorem 3.** If a fixed background has a strictly negative direction in (1), take $N=1$ for that profile. There is a fixed smooth symmetric $R_1$, a number $\beta>0$ and arbitrarily small fixed $\eta>0$ such that the data
$$
 C_0=I+K(A+\epsilon_K R_1),\qquad
 \epsilon_K=\eta e^{-\beta(1-e^{-1})K}                              \tag{16}
$$
give smooth solutions through time one for all sufficiently large $K$, and
$$
 \|D(1)\|_{L^2}\ge c\eta,\qquad
 \|\nabla_a U(1)\|_{L^2}\ge c K\eta
$$
with $c>0$ independent of $K,\eta$. The absolute size of the initial perturbation $K\epsilon_K R_1$ tends to zero in every fixed smooth norm. The growth time and the profile are fixed as $K$ increases.

### 3.1. Leading spectral subspace

Write $\mathcal A=\mathcal A_1$. On the projected $L^2$ space, the operator $\mathcal D J=\Pi(J A)$ is self-adjoint and bounded below by a positive constant. The term $\mathcal K J=-\Pi(p_0\operatorname{cof}J)$ gains one derivative, since $\operatorname{div}(p_0\operatorname{cof}J)=(\operatorname{cof}J)\nabla p_0$ and recovering the projection from divergence has order $-1$. Thus it is compact on $L^2$. In particular the bottom of the spectrum of $\mathcal A=\mathcal D+\mathcal K$ is a negative isolated eigenvalue $-\beta$ of finite multiplicity. For an elementary justification, approximate $\mathcal K$ in operator norm by a finite-rank operator to accuracy below half the floor of $\mathcal D$. On the kernel of that finite-rank operator the form stays strictly positive. The spectral subspace at and below zero must therefore be finite dimensional.

The corresponding eigenvectors are smooth. Indeed $(\mathcal D+\beta)J=-\mathcal K J$. The inverse of $\mathcal D+\beta$ preserves each integer $H^s$ on the projected space. For $s=1$, take difference quotients, use commutation of translations with $\Pi$, and move the term containing the difference quotient of the smooth $A$ to the right. The uniform $L^2$ inverse estimate bounds the difference quotients. At successive orders differentiate the equation first. Products containing derivatives of $A$ use only previously controlled derivatives of $J$ in the same argument. Bootstrapping with the gain of $\mathcal K$ proves smoothness.

Let $P$ be the orthogonal projection onto the bottom eigenspace. We need the Wiener bound
$$
 \|e^{-s\mathcal A}\|\le C e^{\beta s},\qquad s\ge0.                \tag{17}
$$
Shift that finite-dimensional eigenspace up by $2\beta P$. The shifted generator has lower bound $-\beta+\delta_1$ with $\delta_1>0$. The Fourier matrix of $P$ decays rapidly in both indices by the smooth finite basis. Thus the first and second commutator bounds in Section 2.2 of [the main proof](proof.md) hold also for the shifted generator at $N=1$. The column argument there before absorption of the polynomial gives the upper bound $C(1+s^2)e^{(\beta-\delta_1)s}$ for its semigroup. This is at most $C' e^{\beta s}$. On the range of $P$ restore the exact factor $e^{\beta s}$, using boundedness of $P$ in the Wiener algebra. This proves (17).

### 3.2. Nonlinear comparison

Fix a real smooth unit $L^2$ eigenvector $J$ at $-\beta$ and use $R_1=J+J^T$, so $\Pi R_1=J$. Put $s=K(1-e^{-t})$, $s_1=K(1-e^{-1})$, $k=K-s$ and $z=\Pi H/k$. By (9)–(10) of the main proof, which use no gap in deriving the equation,
$$
 z'+\mathcal A z+k^{-1}z=e_1,\qquad z(0)=-\epsilon_K J,\qquad
 \|e_1\|\le C(\|D\|+\|\Sigma\|/k+\epsilon_K)\|z\| .               \tag{18}
$$
Here primes denote derivatives in $s$. For $0\le s\le s_1$ take $K\ge e$ so $k\ge1$. As long as $\int_0^s\|z(b)\|\,db$ is sufficiently small, $\|H/k\|\le2\|z\|$ and
$$
 \|D(s)\|+\|\Sigma(s)\|\le C\int_0^s\|z(b)\|\,db
$$
by integration and (7) with its scalar damping. These estimates follow first with a small cutoff on $D$, which the integrated estimate then maintains.

Put $a(s)=\epsilon_K e^{\beta s}$. The linear solution is $z_L=-(1-s/K)a(s)J$. On a bootstrap interval $\|z(s)\|\le L a(s)$ for a fixed $L>2\|J\|$, one has $\int_0^s\|z\|\le L a(s)/\beta$ and hence $\|e_1(s)\|\le C_L a(s)^2$. The extra scalar damping only reduces the propagator bound (17). Duhamel gives
$$
 \|z(s)-z_L(s)\|\le C_L\int_0^s e^{\beta(s-b)}a(b)^2\,db
 \le C'_L a(s)^2 .
$$
Because $a(s)\le\eta$, choosing $\eta$ small closes the bootstrap through $s_1$. The integral of the velocity Lipschitz norm is then bounded and (7) bounds conformation for each fixed $K$. The smooth continuation argument in [the appendix](coordinates.md) applies, with initial positivity immediate for $K$ large.

At $s_1$ the leading projected velocity gradient divided by $k$ has $L^2$ norm $\eta/e$ and the error is $O(\eta^2)$. Finally $\Pi D(1)=\int_0^{s_1}z(s)\,ds$. The leading term has fixed direction and norm at least $\eta(1-e^{-\beta s_1})/(e\beta)$, and the integrated error is $O(\eta^2)$. This proves both lower bounds. No singular solution has been constructed. The mechanism excludes extension of the load-independent stability estimate to all positive pressure-balanced profiles.
