# Exact coincidence of the old inputs with incompatible physical readings

We use [the notation, sign lemma and test (3)](proof.md). All comparisons here use the specified observer. In [C, §2](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/round.md) the dimensionless scale on a single lift is
$$
 s=R(\alpha_1+\alpha_2-\alpha_0-\alpha_{-1})/4.
$$
The rule uses $H_s(x)=(s^2+(x-s)|x-s|)/2$. On $0\le u_j\le v_j$ it simply gives the readings $R H_s(u_j)$, independently of the interpolation parameter $\beta$. Energy is their arithmetic mean, mass their geometric mean.

## Theorem E

No function of
$$
 (R,R\alpha_{-1},R\alpha_0,R\alpha_1,R\alpha_2,v_1,v_2)
 \tag{E}
$$
alone can give both the first-order proper matter mass on all time-symmetric weak perturbations of bounded Euclidean domains and the exact Misner–Sharp mass on all symmetry-adapted outward round cuts of nonnegative spherical mass. This holds for topological spheres with their unique spin structure and strict DEC somewhere. No continuity of the function is assumed. In C the overestimate of the weak slope is unbounded in units of the true slope.

### 1. Flat prolate surfaces

Start with the convex ellipsoid with semi-axes $(r,r,\ell)$, $\ell\ge r$. Here $K=0$, $F_0=D-H/2$. The graph lemma gives $\alpha_1=\alpha_2=0$ and no further zero eigenvalues. Quaternionic symmetry commutes with the intrinsic Dirac operator and real scalar potential, so $\alpha_{-1}=\alpha_0<0$. Write $s_*=-R\alpha_0/2$.

Let $\lambda_1$ be the smallest positive intrinsic Dirac eigenvalue. Positive Gauss curvature excludes harmonic spinors by Lichnerowicz. Deform $F_*$ to $D$ by turning off its chirality term without crossing zero. Label 0 of $D$ is then $-\lambda_1$. Along $D-t H/2$, $0\le t\le1$, the slope of every ordered eigenvalue is at most $-\min H/2$ wherever differentiable. Indeed locally the slope branches are compressions of the potential in finite clusters and the labels are Lipschitz across crossings. This gives
$$
 \alpha_0(F_0)\le-\lambda_1-\min H/2 .
$$
In the parametrization $(r\sin\theta\cos\phi,r\sin\theta\sin\phi,\ell\cos\theta)$ put $p=(r^2\cos^2\theta+\ell^2\sin^2\theta)^{1/2}$. The azimuthal principal curvature is $\ell/(rp)\ge1/r$ and the meridional one is $r\ell/p^3>0$. The area is $2\pi r\int_0^\pi p\sin\theta\,d\theta\ge\pi^2 r\ell$. In particular
$$
 s_*\ge R/(4r)\ge \sqrt{\pi\ell/r}/8 .
 \tag{6}
$$
At aspect ratio 100, the lower bound alone exceeds 2.21. No numerical Dirac spectrum is used.

### 2. An exact perturbation of the filling

Let $l$ be inward distance in a narrow smooth collar. Take $f(l)$ with $f(0)=0$, $f'(0)=1/(2R)$, $f'\ge0$ nonincreasing and smoothly zero before the collar ends. Extend by the constant value on the core. Then $\Delta f\le0$, strictly negative near the boundary since $\Delta l$ is the negative mean curvature of the inner parallels. Use
$$
 g_\eta=(1+\eta f)^4g_{\rm Eucl},\quad K=0,\qquad 0<\eta<s_* .
$$
The metric on $S$ stays fixed. The constraint and the conformal transformation of the second form give
$$
 \mu_\eta=-4\eta(1+\eta f)^{-5}\Delta f,\qquad
 h_\eta=h_0-(\eta/R)\gamma,\qquad F_\eta=F_0+\eta I/R .
$$
This is smooth initial data with DEC, strict on a collar. Writing $\rho=\mu/(8\pi)$, integration by parts gives the exact proper matter energy
$$
 \int_\Omega \rho_\eta\,dV_\eta
 =-\frac{\eta}{2\pi}\int_\Omega(1+\eta f)\Delta f\,dV_0
 =R\eta+\frac{\eta^2}{2\pi}\int_\Omega|\nabla f|^2\,dV_0.
 \tag{7}
$$
All four labels shift equally. On both ambient constant spinors $\chi$, $\mathcal A_{\eta,a}\chi=-\eta c_a\chi/(2R)$. Their span gives $v_2\le\eta$. All nonzero negative levels at zero start at or below $-2s_*/R$. Thus the smallest modulus of $RF_\eta$ is $\eta$ and contraction (1) gives $v_1\ge\eta$. The tuple (E) is exactly
$$
 (R,\eta-2s_*,\eta-2s_*,\eta,\eta,\eta,\eta).
 \tag{8}
$$
Every $\beta$ in C gives $m=E=R(s_*\eta-\eta^2/2)$, versus $R\eta+O(\eta^2)$ required by (7). The supplied observer here also remains unchanged by the mean-connection balancing of C, and the budget proportional to the norm of the reduced connection is zero.

### 3. A round realization of the same tuple

Choose $s_*>1$. Put $b=\sqrt{s_*^2-1}$, $k=s_*-\eta>0$. Take a round boundary of area radius $R$ in the simply connected space form of curvature $C_0=(1-k^2)/R^2$, bounding the central ball on the increasing branch. Give the ball $K=(b/R)g$. Indeed its radial warping satisfies $r'^2=1-C_0r^2$ and $r'=k$ at the cut. The constraints are
$$
 j=0,\qquad \mu=3(C_0+b^2/R^2)=3(2s_*\eta-\eta^2)/R^2>0 .
$$
A spacetime realization is the warped product with scale factor $1+(b/R)t$ near zero and the given space form as spatial metric. Its pressure is $-\rho/3$. The signed round pairs are $-k\pm\sqrt{1+b^2}$, each doubled. The two residuals are $\sqrt{1+b^2}-k$ by [the round calculation](choice.md). This is exactly (8), but Misner–Sharp requires
$$
 m_{\rm MS}=R(1+b^2-k^2)/2=R(s_*\eta-\eta^2/2).
$$
Equality for every small positive $\eta$ is incompatible with the first-order requirement (7). This proves E.

The round observer here has $b\ne0$. Changing to the balanced frame before reducing the round inputs can change the tuple. The impossibility for **all** tuple functions is for the supplied frame. The explicit failure of C on the ellipsoids also applies in the zero-budget balanced setting. The theorem concerns the seven numbers (E), leaving room for extra geometric or eigenfunction data.

### 4. What a local shell comparison tests

For a Gaussian spatial collar $dl^2+\gamma(l)$, with the increasing coordinate pointing out, the scalar curvature contains $-2\partial_l H$ and terms without a normal derivative of the second form. A jump $\Delta H$ at fixed induced metric and bounded $K$ therefore gives matter energy $-\int_S\Delta H\,dS/(8\pi)$. This explains the first-order normalization in (7) for a uniform jump $-2\eta/R$. It does not identify the energies of strongly gravitating shells with their proper energies. On a round sphere changing $k$ to $k-\eta$ at fixed $b$ gives the exact change $R(k\eta-\eta^2/2)$ in spherical mass. The reversal of sign of the slope at negative $k$ is crucial for [the rigidity tradeoff](sides.md). No nonspherical continuation of this shell law is assumed in E.
