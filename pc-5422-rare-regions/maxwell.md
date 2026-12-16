# A spectral test that includes rare regions and all Bloch phases

Use angular frequency $w>0$, vacuum speed one, permeability one and $1\le\varepsilon\le e_+<\infty$. Write $W=\operatorname{diag}(\varepsilon I_3,I_3)$, and use
$$
 D(E,H)=(i\operatorname{curl} H,-i\operatorname{curl} E),\qquad M=W^{-1}D
$$
with domain $H(\operatorname{curl})^2$ in the energy norm $\|U\|_W^2=\int U^*WU$. The unweighted $D$ is self-adjoint by Fourier transformation. The definition of adjoint in the weighted inner product gives self-adjointness of $M$ on this domain. Equivalently, testing against $D$ shows that a vector in the weighted adjoint domain must itself belong to the domain of $D$. This works in the full space and with quasiperiodic boundary conditions. Zero is present from longitudinal fields. On any spectral subspace away from zero every field is $M$ applied to another field, so $\operatorname{div}(\varepsilon E)=\operatorname{div} H=0$. A distance estimate strictly less than $w$ finds physical spectrum. It is legitimate to use trial fields which are not themselves transverse.

## 1. Vacuum witness

For an air ball of radius $R$ embedded in a supercell take a unit direction $k$ and unit polarization $p\perp k$. Use
$$
 U(x)=\chi(x)(p,k\times p)e^{iw k\cdot x}
$$
with $\chi$ the radial first Dirichlet eigenfunction of the ball, extended by zero. The plane wave part solves the equation in air. The squared residual comes just from the two cross products with $\nabla\chi$. Each has integral $2\|\nabla\chi\|_2^2/3$ by radial symmetry. The squared mass is $2\|\chi\|_2^2$. Hence
$$
 \operatorname{dist}(w,\sigma(M_\kappa))\le
 \frac{\|(M-w)U\|_W}{\|U\|_W}=\frac{\pi\sqrt{2/3}}{R}            \tag{2}
$$
for every Bloch parameter $\kappa$. Translate the fundamental cube to contain the ball and extend with the desired phase. If necessary shrink the ball slightly and take a limit. There is no boundary jump since $\chi$ has zero trace. This witness uses both polarizations as possible trials. It proves spectral presence, without identifying distinct mode multiplicities.

A second useful error bound holds for any cell. After Bloch gauge transformation changing $\kappa$ by $\Delta\kappa$ changes $M$ by a bounded self-adjoint operator of energy norm at most $|\Delta\kappa|$ (the cross product symbol and $\varepsilon\ge1$). Thus any mesh of covering radius $s$ in the Brillouin torus yields upper and lower distance bounds differing by at most $s$. For an $m^3$ uniform grid this is $\sqrt3\pi/(mL)$. Fourier series in lattice translations give the direct integral of the Bloch operators, and norm continuity of the bounded perturbation makes the full-space spectrum the closed union of all fiber spectra. The mesh bound by itself says nothing about errors in a numerical eigensolver.

## 2. An exact limiting criterion

Let $\varepsilon_j$ be the periodically extended samples, with sides tending to infinity. Assume every sequence of translates along a subsequence has a further subsequence converging in local $L^1$. Write $\mathcal H$ for the set of **all** such limits with $j\to\infty$, including those seen only around exceptional positions. Let $d_e(w)$ be the distance to the whole-space spectrum at coefficient $e$, including zero. Then
$$
 \boxed{\ \liminf_{j\to\infty}d_{\varepsilon_j}(w)
       =\inf_{e\in\mathcal H}d_e(w).\ }                          \tag{3}
$$
Consequently a common eventual gap about $w$ exists exactly when the right side is positive. A patch with vanishing volume fraction still counts. No probability distribution on the hull is required.

Here are details of the proof. Write $b_R(e,w)$ for the infimum of the relative residual over nonzero fields supported in a closed ball of radius $R$ anywhere. The localization estimate of [my earlier PC-380 submission, Section 2](https://github.com/DTitovAI/physics-commons-research/blob/32202ab9f59bfb5d2d8ccd9ec07809443d08c4b0/pc-380-patch-criterion/criterion.md) in this normalization reads
$$
 d_e(w)^2\le b_R(e,w)^2\le d_e(w)^2+\frac{2\pi^2}{3R^2}.          \tag{4}
$$
For completeness multiply a spectral trial by all translates of the radial cutoff from (2) and integrate over centers. Mass integrates to the original mass times $\|\chi\|_2^2$. The mixed term vanishes by $\int\chi\nabla\chi=0$. The derivative term is at most $2\|\nabla\chi\|_2^2/3$ times the mass by angular averaging and the bounds on $W$. Some center realizes at most the averaged quotient, up to arbitrary slack. Take the infimum of the original trials. The other direction is the spectral theorem.

A fixed smooth compactly supported trial at a limit coefficient can be transplanted to its approximating translates because $W_j$ and $W_j^{-1}$ converge in local $L^1$. Such trials form a core by cutoff and convolution. This gives the inequality $\le$ in (3).

For the reverse inequality let $d_*$ denote the left hand side. If $d_*=w$ the conclusion is immediate since zero belongs to every spectrum. Otherwise fix $d_*<r<w$ and choose $R$ so that $d_*^2+2\pi^2/(3R^2)<r^2$. Along a realizing subsequence translate trials from (4) to a common ball and take a local limit $e$. Write $U_j$ for the trials normalized to unit energy and $V_j=DU_j$. Both are bounded in ordinary $L^2$ since the residuals are eventually at most some $r'<r$. Extract weak limits $U,V$ with $V=DU$ by distributional testing. The support stays in the closed ball.

The term $\langle U_j,V_j\rangle$ converges to $\langle U,V\rangle$. Indeed embed the ball strictly inside a larger periodic cube. On Fourier modes $|k|>K$ the transverse component of $U_j$ has norm at most $\|V_j\|_2/K$ by the curl symbol, and $V_j$ is transverse. Thus the high-frequency tail of the pairing is uniformly $O(1/K)$, while the finitely many lower coefficients converge. This avoids any compactness claim for the longitudinal fields. The other terms in
$$
 \|V_j\|_{W_j^{-1}}^2 -2w\,\mathrm{Re}\langle U_j,V_j\rangle
       +(w^2-r^2)\|U_j\|_{W_j}^2\ \le\ (r')^2-r^2<0
$$
are weakly lower semicontinuous under the coefficient limit. Indeed the bounded matrix square roots and inverse square roots converge strongly as multipliers on each fixed test field, by local convergence in measure and uniform boundedness. Both quadratic coefficients are positive. The limiting expression is therefore strictly negative. This forces $U\ne0$ and gives $d_e(w)<r$. Letting $r$ decrease to $d_*$ proves (3).

In particular a uniform lower bound $b_R(e,w)>\pi\sqrt{2/3}/R$ **with positive slack uniform in** $e\in\mathcal H$ at some single $R$ is necessary and sufficient. Merely checking the patches of a typical finite sample will not establish this bound. For fixed-length-bounded, bounded-degree straight rod networks a uniform bound on local vertex counts suffices for the compactness assumption. On any bounded region only boundedly many segments can then contribute. Pass to convergent endpoint subsequences on growing balls. Boundaries of the limiting fixed-radius tubes have measure zero, giving local $L^1$ convergence. Here rods can be taken as closed metric tubes around segments.
