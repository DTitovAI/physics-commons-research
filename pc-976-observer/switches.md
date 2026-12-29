# Two switches on smooth spacetime data

We compare the [new prescription](round.md) with two simpler modifications of (5) of [P]. Both counterexamples concern changes in the measured mass itself. They occur in the strict dominant-energy regime.

## 1. A forced scalar conversion

Write $z=m_0/R$ for the old reading after [balancing](spherical-geometry.md). A conversion depending only on this number and required to give the nonnegative spherical mass on every symmetric round cut is forced to be
$$
 J(z)=\tfrac12 z(1+|1-z|),\qquad z\ge0 .
$$
Indeed ordinary caps of a static round three-sphere have $0\le k\le1$, $b=0$, $z=1-k$ and target $z-z^2/2$. Include a flat ball for $k=1$. The equators of the expanding or contracting closed models in §4 of the paper have $k=0$, $z=\sqrt{1+b^2}$ and target $z^2/2$, covering the rest. The one-sided derivatives at one are zero and one. This kink in numerical input matters only if actual smooth data can cross it transversely.

For clarity, using an arbitrary prescribed observer instead fails even before the differentiation test. The pairs $(k,b)=(1/2,0),(3/4,3/4)$ give the same $z=1/2$ before balancing but targets $3/8,1/2$. Both arise on latitude spheres of a closed homogeneous model with $k=\cos\chi$ and $b=\dot a\sin\chi$, $a$ linear in time near the cut.

## 2. A genuine crossing at the scalar threshold

Normalize $R=1$. On the unit two-sphere with metric $\omega$ choose a small nonzero real $\epsilon$ and take $\gamma$ proportional to $e^{2\epsilon P_2(\cos\theta)}\omega$ with area $4\pi$, where $P_2(t)=(3t^2-1)/2$. The curvature is $1+4\epsilon P_2+O(\epsilon^2)$ by the conformal formula. It is analytic and nonconstant. Its first positive Dirac level $\lambda$ is strictly above one by the equality case of [D], with multiplicity two by quaternionic symmetry and the isolated cluster at the round metric. It tends to one as $\epsilon\to0$.

Realize the data $h=k\gamma$, $K_T=0$, $Z=0$ for all sufficiently small signed $k$. Start with the static spacetime product of time and a round hemisphere. Near the boundary use the outward distance coordinate $\tau\le0$ with spatial metric $d\tau^2+\cos^2\tau\,\omega$. Add to its angular part
$$
 \eta(\tau)\big(\gamma-\omega+2\tau k\gamma\big)
$$
where a fixed smooth cutoff is one near zero and supported in this collar. This also extends across zero. The boundary derivative gives exactly $2k\gamma$. The perturbation is small in $C^2$ uniformly for small $|k|,|\epsilon|$. The original stress tensor in units of $8\pi$ has density 3 and pressures $-1$. In the perturbed static product the flux remains zero and strict dominance persists by continuity. The observer reduction is the identity on these data, including the zero pair at $k=0$.

Here $F=D_\gamma-kI$, $s=\lambda$, $u_1=u_2=\lambda-k$. For $0\le k<\lambda$ the smallest singular value of $F$ is $\lambda-k$. Contraction gives $v_j\ge\lambda-k$. Thus as $k$ increases past $k_0=\lambda-1>0$ the old $z=\lambda-k$ crosses one. The left and right slopes of $J(z)$ with respect to $k$ are $-1$ and zero there. The new mass divided by $R$ is instead
$$
 \tfrac12(\lambda^2-k^2)
$$
on this interval. It has the same slope $1-\lambda$ from either side. Its excess over the Hawking value $(1-k^2)/2$ on these data is exactly $(\lambda^2-1)/2$, positive for every such nonround metric. This is a genuine difference of prescriptions.

## 3. A second crossing after using the measured scale

Try the measured scale $s$ but retain the hard minimum, giving $H_s(\min(u,v))$. Reverse the sign by putting $k=-t$ with $t>0$ small in the same family. Now $u=\lambda+t$ and
$$
 2\mathcal A^*\mathcal A=2\nabla^*\nabla+2tD_\gamma+t^2 I.
$$
The intrinsic quaternionic structure commutes with the derivative and Clifford action, so the lowest eigenvalue has complex multiplicity at least two. Thus $v_1=v_2=v$. By the variational characterization,
$$
 \Phi(t)=v^2-(\lambda+t)^2
 =\inf_{\|\psi\|=1}\big(2\|\nabla\psi\|^2-\lambda^2+
 2t(\langle D_\gamma\rangle_\psi-\lambda)\big)
$$
is concave. It is locally Lipschitz since the first derivative operator changes by bounded multiplication.

We have $\Phi(0)>0$. Equality in $2\|\nabla\psi\|^2\ge\|D_\gamma\psi\|^2\ge\lambda^2\|\psi\|^2$ for a minimizing spinor would give both a twistor spinor and $D_\gamma^2\psi=\lambda^2\psi$. In dimension two the twistor square is $\nabla^*\nabla-D_\gamma^2/2=(D_\gamma^2-K_\gamma)/2$ by Lichnerowicz, with $K_\gamma$ Gauss curvature. Hence $(\lambda^2-K_\gamma)\psi=0$, impossible for a nonzero smooth spinor since the nonconstant analytic curvature differs from $\lambda^2$ on a dense set.

Conversely, evaluate the infimum on a unit spinor of eigenvalue $-\lambda$. This gives
$$
 \Phi(t)\le\lambda^2-\langle K_\gamma\rangle_\psi-4\lambda t .
$$
For every fixed sufficiently small $t>0$ this is negative for metrics sufficiently near round. Thus the first zero $t_*$ is positive and tends to zero. Both one-sided derivatives of the concave function there are at most $-\Phi(0)/t_*<0$. It stays negative thereafter on the interval. Since $v-u=\Phi/(v+u)$, the hard minimum has different one-sided slopes, which survive $H_\lambda$ because $H_\lambda'(\lambda+t_*)=t_*>0$.

In (1) the weight at this crossing is positive, since $u=v=\lambda+t_*>\lambda$. Thus $X_s=u+O((t-t_*)^2)$ by the Lipschitz estimate for $v$. The new output has derivative $t_*$ from both sides. This calculation needs no differentiability of the lowest residual level at the crossing. It proves removal of these two kinks, without a claim of smoothness at all spectral crossings.

## 4. Why not also preserve monotonicity in the signed input?

Consider a response on numerical inputs at fixed scale $s=1$ that agrees with $H_1(u)$ on $u\le v$. Fix $0<v<1$. Round caps with $b=0$ and $k=\pm(1-v)$ respectively require the same value $v-v^2/2$ at $u=v$ and $u=2-v$. Monotonicity in $u$ would force constancy between the two, contradicting the left derivative $1-v>0$ at $u=v$ if the response is differentiable. Both endpoint data occur even in static round hemispherical or larger caps with strict dominance.

Our choice drops monotonicity in this input. For $v=1/2$, $s=1$, at $u=1/2,3/4,3/2$ it gives $3/8,13524/34969,3/8$. The middle point is a numerical control. We have not assumed a geometric path at fixed $v$ or proved a failure of monotonicity along any particular spacetime flow.
