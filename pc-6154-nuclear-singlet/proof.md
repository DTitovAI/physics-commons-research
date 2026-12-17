# Orientation controls the third energy difference at a two-electron nuclear ground density

Denis Titov · Independent researcher

## 1. Claim

The question [PC-6154](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6154) concerns the coupling derivative of the constrained search with density fixed at a physical Coulomb ground state. We use atomic units, electron spin one half, kinetic energy $-\Delta/2$ per electron, and no external potential except that of **six fixed unit point nuclei** in the physical problem.

Place three protons at the vertices of an equilateral triangle of circumradius $a$ in the horizontal plane, centered at the origin, one vertex on the positive first axis. Put a second copy at height $R$. Either leave its orientation unchanged (case $+$), or turn it through $\pi$ around its vertical axis (case $-$). Let $n_R^\pm$ denote the spin-summed density of the actual two-electron ground state at physical interaction strength 1 in the respective geometry. Each density has mass two. These systems need not be at equilibrium with respect to nuclear motion.

**Theorem.** Fix $a$ sufficiently large. For every fixed $s>0$, $h>0$ with $s+3h<1$ and all sufficiently large finite $R$,
$$
\Delta_h^3 F_s[n_R^\pm]
= \pm 6 h^3 B(a) R^{-9} + O(R^{-10}),\qquad B(a)>0 . \tag{1}
$$
Here the difference is last value minus three times the third plus three times the second minus the first, at couplings $s,s+h,s+2h,s+3h$. The same coefficient works for both orientations. The values for a single difference use **one unchanged physical density**, including its tails. The statement holds for the canonical ensemble search in the question and for pure singlets.

In particular choose $s=h=1/5$ and the turned triangle. Concavity and finiteness of $F$ in the interior imply local absolute continuity. Its right derivative, minus the constant Hartree term, is $W$. Convexity of $W$ would imply
$$
\Delta_h^3 F_s=\int_0^h [W_{s+u+2h}-2W_{s+u+h}+W_{s+u}]\,du\ge0,
$$
contradicting (1). The positive comparison in the other orientation is for a finite stencil and does not establish global convexity. We take no derivatives of a varying family of ground densities. There is no uniformity claim as $s$ or $h$ tends to zero.

This supplies a two-electron nuclear counterexample candidate, the smallest possible electron number because the interaction vanishes for one electron. Prior work includes an unrestricted **three**-electron nuclear violation of [Xiuzhi Yang](https://doi.org/10.5281/zenodo.24720854) and a two-electron smooth-confinement violation of [CXY-one](https://github.com/CXY-one/n2-coulomb-adiabatic-connection/blob/517a7a472f104f145c9cbacdbb96d5e566f1dc7b/pdfs/N2_Coulomb_Curvature_Preprint_EN.pdf). We make no claim of priority for unrestricted nonconvexity. See [log.md](log.md).

## 2. A dual family with centered interaction

Write $t=1/R$, use local coordinates $x,y$ at the two centers, and denote the fragment sites by $a_i$ and $b_i$ in those coordinates. Let
$$
h_A=-\tfrac12\Delta-\sum_i |x-a_i|^{-1},\qquad
h_B=-\tfrac12\Delta-\sum_i |y-b_i|^{-1}.
$$
Their common ground energy is $e<0$. Denote the normalized positive ground functions by $u,v$. They are simple, isolated and related by the identity or the specified rotation. Let $\Phi=u\otimes v$, $H_0=h_A+h_B$, $E_0=2e$, $S=(H_0-E_0)^{-1}_{\Phi^\perp}$ extended by zero on $\Phi$. Write $E_x,E_y$ for integration in one coordinate with probability $u^2\,dx,v^2\,dy$ respectively.

In the separated assignment the interelectron potential is
$$
|Re_3+y-x|^{-1}=\sum_{j=1}^m t^j L_j(x,y)+\text{remainder}.
$$
Use its ordinary multipole expansion, so $L_j$ is homogeneous of degree $j-1$ in $y-x$, $L_1=1$, $L_2=x_3-y_3$, and $L_3=[3(y_3-x_3)^2-|y-x|^2]/2$. Define
$$
C_j=(1-E_x)(1-E_y)L_j,\qquad D_j=L_j-C_j.
$$
$D_j$ is a sum of two one-variable polynomials $d_j^A(x)+d_j^B(y)$, dividing the subtracted constant equally. Thus $C_1=C_2=0$. Both dipole means are zero by the triangle symmetries and
$$
C_3(x,y)=x_1y_1+x_2y_2-2x_3y_3=:M(x,y). \tag{2}
$$

For a fixed large integer $m$ add to the physical external potential, **for use as a lower bound**, the one-body potential $(1-\lambda)d_R$, where near each fragment $d_R$ equals $\sum_{j\le m}t^j d_j^{A,B}$ in its own coordinates. Multiply these two functions by translated smooth cutoffs equal to 1 through radius $R/6$, zero beyond $R/5$, and add them. Their supports are disjoint and $\|d_R\|_\infty=O(t)$ since the degrees are at most $j-1$. Let $\mathcal H_\lambda$ be the resulting two-electron Hamiltonian with repulsion $\lambda/|r_1-r_2|$ and electronic infimum $\mathcal E_\lambda$. In particular $\mathcal H_1$ is exactly physical. Nuclear repulsion is omitted consistently.

In the separated assignment the expansion of $\mathcal H_\lambda$ is
$$
H_0+\sum_{j=1}^m t^j V_j,\qquad
V_j=A_j+\lambda C_j,\qquad
A_j=D_j-\sum_i L_j(x,b_i)-\sum_i L_j(a_i,y). \tag{3}
$$
$A_j$ is a sum of one-body terms and $A_1$ is constant. On $|x|,|y|\le R/6$ the omitted multiplication is bounded by $C_m t^{m+1}(1+|x|+|y|)^m$ by Taylor's formula. For the exact physical density $n=n_R^\pm$, the variational principle gives
$$
F_\lambda[n]+\int (V_{\rm nuc}+(1-\lambda)d_R)n\ \ge\ \mathcal E_\lambda . \tag{4}
$$
The integral is affine in $\lambda$. No claim that the auxiliary ground state at another coupling has exactly this density is used.

## 3. Precision needed in (4)

The details in [localization.md](localization.md) prove the following for couplings in any fixed compact subinterval of $(0,1]$ including 1. Work on symmetric spatial functions, which have the true bottom because a positive scalar ground function is symmetric and may be paired with the antisymmetric spin singlet. The lower bound in (4) also applies to every spin sector.

1. There is a uniform positive gap above the simple symmetric spatial ground state at large $R$ for each fixed triangle. The ground energy admits (3)'s ordinary simple-eigenvalue expansion through any required fixed order $m$. The coefficients are those for one assigned product, with no factor of two.
2. In the box near the assigned product the normalized positive spatial amplitude $\Psi_\lambda$ is, to any fixed algebraic order, $1/\sqrt2$ times the normalized fragment expansion. The other assignment gives its transpose. The error after cutting off and symmetrizing the expansions is $O(t^{m+1})$ globally in $H^1$ and in $L^\infty$ on any fixed multiple of the logarithmic windows used below. In particular the first change from $\Phi$ occurs at order two. All coefficient functions and their first derivatives decay with any exponential rate strictly below $\sqrt{-2e}$ in $|x|+|y|$ (for the first derivatives the estimate in weighted $L^2$ suffices).
3. The expansion of $\sqrt2(\Psi_\lambda-\Psi_1)$ in the assigned region through degree four is
$$
(\lambda-1)(t^3 z_3+t^4 z_4),\qquad z_j=-S C_j\Phi . \tag{5}
$$
Each $z_j$ is orthogonal to the ground function in each coordinate separately. Indeed $C_j\Phi$ has this property by centering, and $S$ preserves the two excited subspaces. There is no contribution from the order-one scalar shift. A product with a nonconstant lower perturbation already costs order five.

[The exact density adjustment](density.md) replaces (5) by a perturbation of the **pair probability** with both one-coordinate marginals exactly zero. After taking its square root we obtain a normalized symmetric spatial trial $\widetilde\Psi_\lambda$ with density $n$ and
$$
\|\widetilde\Psi_\lambda-\Psi_\lambda\|_{H^1}=O(t^5). \tag{6}
$$
For normalized vectors the excess in the auxiliary form is exactly the shifted form of their difference, by the eigen-equation. This form is uniformly bounded above by a constant times the squared $H^1$ norm by Coulomb form bounds and the bounded correction. Using the trial singlet for the upper bound and (4) for the lower bound proves
$$
F_\lambda[n]=\mathcal E_\lambda-\int (V_{\rm nuc}+(1-\lambda)d_R)n+O(t^{10}). \tag{7}
$$
This holds simultaneously for the four fixed couplings and for either search. It is essential here that the amplitude error is squared. Simply discarding a density change of order six in the energy would not suffice.

## 4. The sign is a square after choosing the orientation

The Taylor coefficients in (3) contain $\lambda$ only through terms of degree at least three in $t$. Every term of $\lambda$-degree at least three therefore has order at least nine in $t$. At order nine the only cubic term is the third Rayleigh–Schrödinger coefficient using $M$ three times. All polynomials of $\lambda$-degree at most two drop out of the third difference. Since $\langle\Phi,M\Phi\rangle=0$, the relevant coefficient is
$$
B_\pm=\langle S M\Phi, M S M\Phi\rangle . \tag{8}
$$
For example insert only $M$ as perturbation with formal parameter $\epsilon$. Intermediate normalization gives the first correction $-S M\Phi$, the second $S M S M\Phi$ and hence (8). The general recurrence is recorded in [localization.md](localization.md). No convergent perturbation series for a polynomially unbounded potential is assumed.

Let $d=(1,1,-2)$ and $k=h_A-e$. For $i,j,l\in\{1,2,3\}$ put
$$
T_{ijl}(b,c)=\langle e^{-bk}x_i u,\ x_j e^{-ck}x_l u\rangle,\qquad b,c\ge0.
$$
All functions are real. In particular
$$
B_+=\sum_{i,j,l}d_i d_j d_l\int_0^\infty\!\int_0^\infty
               T_{ijl}(b,c)^2\,db\,dc . \tag{9}
$$
To verify this, use $S M\Phi=\sum_i d_i\int_0^\infty (e^{-bk} x_i u)\otimes(e^{-b(h_B-e)} y_i v)\,db$. The ground projections vanish separately. Exponential decay in semigroup time in $L^2$ follows from the fixed fragment gap. For the inserted coordinate one can first truncate $x_j,y_j$ and then pass to the limit. In detail, $\|\,|x|e^{-bk}x_i u\|_2$ is uniformly bounded. Differentiate the squared norm with a bounded Lipschitz truncation $w_L=\min(|x|,L)$ of the weight. Its derivative is
$$
-2\langle w_L f,k w_L f\rangle+\|f\nabla w_L\|_2^2\le\|f\|_2^2,\quad f=e^{-bk}x_i u .
$$
The right side is integrable in time, and the initial moment is finite. Use form approximation or start at positive time and then take the initial limit with fixed truncation. Each truncated tensor factor is therefore bounded by $C\exp(-\gamma\max(b,c))$ using the moment on either side. The spatial product in (8) is integrable by exponential decay, justifying the limit. The same bound and strong continuity imply continuity at $(0,0)$ by moving the middle coordinate to the unchanged side of each difference.

Reflection in the horizontal plane forces $T_{ijl}=0$ if an odd number of its three indices are 3. Every remaining coefficient in (9) is positive. Turning the second triangle by $\pi$ transforms its tensor by a sign for each horizontal index. Every surviving tensor has an odd number of horizontal indices. Thus $B_-=-B_+$ exactly.

Finally $T_{111}(0,0)=\int x_1^3u^2$ is nonzero for sufficiently large fixed $a$. Indeed the probability of the rescaled variable $x/a$ tends with third moments to equal masses on the three unit vertices. A hydrogen trial gives $e\le-1/2$. With $r$ the distance to the nearest vertex in physical coordinates, the potential outside $r>b_0$ is bounded below by $-3/b_0$. Choose $b_0$ large and use the eigenfunction identity with weight $\exp(\gamma\min((r-b_0)_+,L))$ and small fixed $\gamma$. The derivative term is absorbed outside. The inside attraction is bounded uniformly by Hardy and the uniform kinetic bound obtained by absorbing the three Coulomb terms. This gives a uniform exponential moment in $r$, also as $L\to\infty$. The three nearest-site cells have equal mass by the rotation symmetry of the simple ground state. Consequently
$$
a^{-3}\int x_1^3u^2\ \longrightarrow\ \tfrac13\big(1+2(-1/2)^3\big)=\tfrac14 .
$$
Hence $B(a)=B_+>0$ by continuity on a square of positive area. Taking the third difference in (7) proves (1).

## 5. What the argument uses

Two orders of limits matter. The fragment geometry is fixed **before** taking $R$ large. No uniform lower bound on a tunneling gap as $a\to\infty$ is needed. The four couplings stay strictly positive as the separation tends to infinity. A weak-coupling theorem at zero is compatible with (1).

The same sign proof works for fixed copies of any two identical planar finite nuclear fragments with a simple isolated one-electron ground state, centered at its dipole mean, and a nonzero third moment tensor. For the explicit equilateral example the preceding argument supplies that nonvanishing. For the general observation the sites lie in the symmetry plane and the same localization proof uses the fixed total fragment charge. Neither a lattice approximation nor a smooth surrogate physical potential is used.

## 6. Persistence without nuclear symmetry

**Corollary.** Fix a stencil as in (1) and choose the turned configuration with $a$ and then $R$ sufficiently large but finite. There is an open neighborhood in the full space of six labeled three-dimensional proton positions on which the third difference remains strictly negative. The physical density is recalculated for each configuration. There is no uniform assertion on the size of the neighborhood as $R$ tends to infinity.

**Proof.** Denote the original nuclear positions by $q$ and nearby ones by $q'$. We first check that the physical positive normalized ground amplitudes $\Psi'$ converge to $\Psi=\Psi_1$ in both $H^1$ and $L^\infty$ as $q'\to q$.

For one translated Coulomb term, its difference $w$ from the original has $L^2(\mathbb R^3)$ norm $C|q_i'-q_i|^{1/2}$. Scale by the displacement. The two singularities are locally square integrable, and their difference at infinity is $O(|x|^{-2})$. Thus the change in the form is $o(1)$ times the squared $H^1$ norm by the three-dimensional $H^1$ to $L^4$ bound in the affected coordinate and integration over the other. The Coulomb form bound makes the shifted form norm equivalent to $H^1$. Equivalently the shifted resolvents converge in norm by inserting the form perturbation between inverse square roots and using a Neumann series. The simple isolated symmetric ground state and its binding persist. Positivity fixes the sign, and convergence of its form value in the original form then upgrades $L^2$ convergence to $H^1$ convergence. These ground states are still absolute by the argument of [localization.md](localization.md).

For uniform convergence write $H,H'$ for the physical Hamiltonians and $E,E'$ for their energies. Use $\Psi'=e^{E'}e^{-H'}\Psi'$ and the corresponding identity for $\Psi$. The term with $\Psi'-\Psi$ on the right tends to zero uniformly by (L1) at time one. For the change of the semigroup on $\Psi$ use Duhamel's formula
$$
(e^{-H'}-e^{-H})\Psi
=-\int_0^1 e^{-\tau H'}(H'-H)e^{-(1-\tau)E}\Psi\,d\tau .
$$
This follows by differentiating on the common Coulomb operator domain, since all translated Coulomb multipliers are infinitesimally Laplacian bounded. For each changed term (L1) gives
$$
\|e^{-\tau H'} w(x)\Psi\|_\infty
\le C \tau^{-3/4}\|w\|_{L^2(\mathbb R^3)}\|\Psi\|_\infty .
$$
Indeed the heat average of $|w|^2$ uses only the three affected coordinates. The time singularity is integrable, giving the asserted uniform convergence.

For each stencil coupling keep fixed the signed function
$$
J_\lambda=\widetilde\Psi_\lambda^2-\Psi^2
$$
from [density.md](density.md), in the original laboratory coordinates. Both marginals vanish identically and its support lies in the two fixed compact boxes. On these boxes $\Psi$ and every $\widetilde\Psi_\lambda$ have a strictly positive common lower bound by (D1)–(D2) and the lower bound on $\Phi$. It can be very small. Hence $\sqrt{(\Psi')^2+J_\lambda}$ is well defined for all sufficiently small displacements and has exactly the new physical density $n'$ when paired with singlet spin. It converges in $H^1$ to $\widetilde\Psi_\lambda$. Indeed on the boxes the radicands converge in $H^1$ and uniformly with a fixed positive lower bound, so the chain rule gives the claim. Outside the boxes the new amplitude is $\Psi'$, and the traces match since the added probability has zero boundary trace.

For the lower bound at $n'$ use (4) **with the original auxiliary Hamiltonian unchanged**. Its right side after subtracting the integral converges to the original lower bound by $H^1$ convergence and form continuity. For the upper bound use the new trial just obtained, whose internal energy converges by the same continuity. At $q$ the upper bounds for the positive coefficients of the stencil and the lower bounds for its negative coefficients already give a strictly negative total, by the $O(R^{-10})$ gaps in (7) and the leading negative term in (1). Keep $R$ fixed. These four continuous bounds preserve the strict sign for every sufficiently small perturbation of the six positions. No continuity theorem for the constrained search as a functional of arbitrary densities is used. $\square$
