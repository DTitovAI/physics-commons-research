# A one-sided obstruction to a separated vortex upstream of the solid

**PC-727, partial result.** Use the uniformly damped approximation of [the preceding note](../followup/uniform.md). Write $v_k(z)=u_{R_k}(s_k z)$, $s_k\to\infty$, $0<s_k\le R_k$, with uniform speed and Dirichlet bounds. Its vorticity satisfies in the scaled fluid
$$
-\epsilon_k\Delta\omega_k+v_k\cdot\nabla\omega_k+\epsilon_k q_k^2\omega_k=0,
\qquad \omega_k=\operatorname{curl}v_k,\quad \epsilon_k=\nu/s_k,\quad q_k=s_k/R_k .
\tag{1}
$$
The stream function $\nabla\psi_k=(-v_{k,2},v_{k,1})$ is normalized by $\psi_k=0$ on the shrinking solid. Take strong local $L^2$ convergence of velocities and local uniform convergence of stream functions to $v,\psi$. Write $\omega=\operatorname{curl}v$. Orient coordinates with $b=B e_1$, $B>0$. Upstream means smaller $x$.

## 1. A transverse section

Let $I=[a,d]$ with $a<d<0$. Suppose there are $T,\beta,Y>0$ such that

1. $|\psi_k|>2T$ on $I\times\{|y|>Y\}$ for all sufficiently large $k$.
2. On $I\times[-Y,Y]$ the limit velocity is continuous and $v_1\ge 2\beta$ wherever $|\psi|\le 2T$.

**Lemma.** The curls are uniformly bounded in $H^1$ on the whole half-plane $x<a$. Moreover on each fixed closed interval $I'$ interior to $I$,
$$
\int_{\{x\in I',\ |\psi_k|\le T/2\}}\omega_k^2\le C_{I'}\epsilon_k .
\tag{2}
$$

**Proof.** Let $G_k\subset I$ consist of the good sections on which
$$
\sup_{|y|\le Y}|v_{k,1}(x,y)-v_1(x,y)|\le\beta .
$$
The omitted length tends to zero. For the difference $D$ the integral in $x$ of the squared vertical supremum is at most $C_Y(\|D\|_2^2+\|D\|_2\|\partial_yD\|_2)$ by one-dimensional Sobolev and Cauchy–Schwarz, with norms on the fixed rectangle. Thus by stream convergence and the two hypotheses, $v_{k,1}\ge\beta$ on $x\in G_k$, $|\psi_k|\le T$ for large $k$. No rate of convergence is used.

Let $H_k$ be zero to the left of $I$, one to its right, and have derivative $\mathbf1_{G_k}/|G_k|$ on $I$. Choose a smooth $0\le g\le1$ supported in $(-T,T)$ and equal to one on $[-T/2,T/2]$. Put
$$
\eta_k=1-H_k(x)g(\psi_k).
$$
This is zero near the solid since $d<0$, and one on the upstream half-plane $x<a$. Its Lipschitz norm is bounded independently of $k$. Crucially
$$
v_k\cdot\nabla\eta_k=-H_k' g(\psi_k)v_{k,1}\le0 .
$$
Test (1) with $\eta_k^2\omega_k$, first including a squared radial cutoff of radius $L$. Its convective derivative costs at most $C/(\epsilon_k L)$ after division by viscosity, by global enstrophy and bounded speed. Let $L$ tend to infinity **at fixed $k$**. By integration by parts, Young and Fatou,
$$
\frac12\int\eta_k^2|\nabla\omega_k|^2
+q_k^2\int\eta_k^2\omega_k^2+
\frac1{\epsilon_k}\int\eta_k H_k' g(\psi_k)v_{k,1}\omega_k^2
\le 2\int|\nabla\eta_k|^2\omega_k^2\le C .
\tag{3}
$$
No wall term remains. The first term gives the upstream bound. On good sections where $H_k\le1-\gamma$ for some fixed $\gamma>0$ and $|\psi_k|\le T/2$, the transport weight before division by viscosity is at least $\gamma\beta/|I|$.

To obtain (2) on **all** sections together in $I'$, apply the first part on a subinterval strictly to its right inside $I$. The upstream $H^1$ estimate for curls gives local $H^2$ velocity bounds by the div-curl equations on a slightly larger rectangle around $I'\times[-Y,Y]$ away from zero. Thus the velocities converge uniformly on this compact rectangle. Redo the test on an interval surrounding $I'$ inside that region, now with every section good and a fixed terminal fraction to the right of $I'$. This proves (2).


## 2. No distant crossings on the outermost scale

Suppose $s_k/R_k\to0$ and on every further sequence of radii $t_k$ with $t_k/s_k\to\infty$, $t_k\le R_k$, all profiles are constant, including after extraction of subsequences. Call this **no larger nonconstant scale**. No hypothesis on smaller scales is needed.

Then for any choice $t_k/s_k\to\infty$,
$$
u_{R_k}(t_k\,\cdot)\longrightarrow b\text{ in }L^2_{\rm loc},\qquad
t_k^{-1}\psi^{\rm physical}_{R_k}(t_k z)\longrightarrow Bz_2
\text{ locally uniformly}.
\tag{4}
$$
For $t_k/R_k\to\infty$ use $\|u_{R_k}-b\|_2\le C R_k$ and the stream normalization. If $t_k/R_k$ stays bounded above and away from zero, use the constant profile at $R_k$ and the same global $L^2$ bound to identify that constant. If $t_k/R_k\to0$ consider the block from $\lfloor\log_2 t_k\rfloor$ to $\lfloor\log_2 R_k\rfloor$. Its maximum fluctuation tends to zero by the hypothesis and compactness. The terminal mean tends to $b$. Proposition 2 of the [original proof](../proof.md), with the damping error and noncompact div-curl argument of [Section 5](../followup/uniform.md), forces the first mean to tend to $b$ as well. The ratio of $t_k$ to its lower dyadic scale lies in $[1,2)$, so every constant limit at $t_k$ equals $b$. The stream limits follow by convergence of gradients and the value at zero. The subsequence principle covers all ratios.

For any fixed bounded interval $I$ and fixed $T$, the first hypothesis of the lemma follows. Otherwise take $x_k\in I$, $|y_k|\to\infty$, with $|\psi_k(x_k,y_k)|\le2T$. Apply (4) at $t_k=s_k|y_k|$ at points $(x_k/|y_k|,\operatorname{sign}y_k)$. The normalized stream would tend to $\pm B$ on a subsequence, contradicting the bounded strip value divided by $|y_k|$.

## 3. An upstream pair is impossible under these conditions

Take the symmetric pair described by [Choi, Jeong and Sim](https://arxiv.org/pdf/2406.11379), Theorems 1.1, 1.2 and Remark 1.5. Use coordinates in its moving frame oriented with positive horizontal exterior flow. In their coordinates one can reverse the moving-frame velocity, giving the stream $W y-\psi_{\rm lab}$ up to positive scaling, a dilation and horizontal translation. The axial stream value is zero. In the upper half-plane the patch occupies the negative stream region up to null sets. In the lower half-plane use odd reflection. Bounded constant patches give continuous velocity by the local integrability of the Biot–Savart kernel and the bounded support.

Suppose the entire support of this pair is strictly upstream of the collapsed solid, with a vertical gap. Choose $I=[a,d]\subset(-\infty,0)$ in that gap with the support strictly to the left of $a$. On the upper part of the gap the stream is harmonic, nonnegative and not identically zero by its growth at infinity. Thus it is strictly positive there. Hopf's boundary point lemma on the axis gives $\partial_y\psi>0$ uniformly over $I$ by compactness. Oddness controls the lower part as well. First use Section 2 with $T=1$ to obtain $Y$, then shrink $T$ using the compact rectangle. This verifies the section hypotheses.

Section 1 implies $\omega\in H^1(\{x<a\})$. But the limiting curl takes only three values almost everywhere there, zero and the two nonzero constant patch values. Sobolev locality gives zero gradient almost everywhere, impossible on the connected half-plane containing both the patches and the exterior. Thus the strictly upstream pair with no larger nonconstant scale is excluded. The same reasoning works for any nonconstant finite-valued vorticity on that half-plane under the two section hypotheses.

## 4. Scope

A cutoff that equals one downstream and vanishes around the obstacle would have to increase along incoming trajectories. The sign in (3) would be lost. Nor does absence of vorticity near the origin alone guarantee a global transverse section with no other near-zero crossings. No realization of a displaced vortex by actual viscous flows has been assumed as a fact.

