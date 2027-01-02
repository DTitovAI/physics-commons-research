# Small spatial geodesic spheres, including the first vacuum four-vector

[Definition](proof.md) · [Conventions and integrated identity](optical/proof.md) · [Independent contractions](local.py)

Let $S_s$ be a geodesic sphere of small radius $s$ about $p$ on a smooth spacelike slice with its outward orientation. Use the spin axes at $p$ in an oriented orthonormal basis, transported as described below. Write $n$ here for the unit spatial radial direction. The area radius is $R=s+O(s^3)$. Under the initial dominant energy condition, with **arbitrary** $K(p)$,
$$
 M=\frac{s^3}{6}\big(\mu I+\sigma(j)\big)(p)+O(s^4).                \tag{14}
$$
For the following vacuum formula suppose $\mu=j=0$ in a neighborhood, again for arbitrary $K(p)$. Put $A=\mathrm{Ric}_3+(\mathrm{tr} K)K-K^2$, $L_{ijk}=\nabla_k K_{ij}(p)$, $B_{ab}=\epsilon_{aij}L_{bji}$. Take $A$ at $p$ unless the argument is displayed or derivatives are used. The matrices $A,B$ are the electric and curl tensors in the stated curvature convention in spacetime vacuum. In terms of initial data alone $A,B$ are real symmetric trace free by the constraints. For a row vector use $\sigma(v)=v_i\sigma_i$, complex linearly. Then
$$
 M=\frac{s^5}{90}\left[(|A|^2+|B|^2)I
 -2\sum_k \sigma(A_{k\cdot}\times B_{k\cdot})\right]+O(s^6).         \tag{15}
$$
Norms in this note use the full sum of component squares. This is the Bel–Robinson quadratic combination, with the sign of the spatial entries fixed by $B$ and the convention for $M$. The formula is for the matrix. When its leading term is null it does not give a positive leading rest mass.

The earlier [boundary calculation, §6](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md) left an $O(s^5)$ error for $K(p)=0$. For a classical comparison [Brown, Lau and York, p. 1](https://arxiv.org/pdf/gr-qc/9810003#page=1) obtain the vacuum energy coefficient $1/90$ for a different energy on light-cone cuts. Here the cuts are spatial and we calculate all components for (4). The coefficient is an output of the calculation. It is not used to choose either projection.

## 1. The low plane

In spatial normal coordinates use the two columns $U$ obtained by radial parallel transport with the Sen connection, starting at the identity. Its radial gauge connection is
$$
 \mathcal D_i U=U\left(\tfrac12 x^j F_{ji}(p)+O(|x|^2)\right).
$$
This follows by integrating $\rho x^j F_{ji}(\rho x)$ from $\rho=0$ to $1$ in radial gauge. No unitarity is assumed. In spatial parallel axes $U=I+O(s)$, improved to $O(s^2)$ when $K(p)=0$. The same orders hold for the optical change of normal since $Z=O(s)$, the angular metric is round to $O(s^2)$, and the ingoing norm is $1+O(s)$, with both first-order errors absent if $K(p)=0$. Use the boosted columns $e^{-f\Gamma/2}U$ as comparison trials, where $f$ takes the slice to the optical normal. Their boundary form is the slice form by congruence. Orthonormalize by the positive inverse square root of their mean Gram matrix and call the isometry $J$. Use the polar projection of $J$ to the low plane for the axes.

In round density identification the selected operator is $T_s=T_0+O(s)$ from $H^1$ to $L^2$, with $T_0=D_\omega-1$. Its zero doublet consists of constant Cartesian spinors. The perturbation and the changes to the normalized trials are $O(s^2)$ if $K(p)=0$. All these coefficient estimates follow from Taylor expansion in the smooth polar frame on the blown-up sphere and mean-zero elliptic inversion. The rate $T_s J=O(s^2)$ holds even for general $K(p)$ by radial transport and the boost congruence. Write $Q=I-JJ^\dagger$. The inverse of $QT_s Q$ on the complement is uniformly bounded into $H^1$ by the round gap and graph perturbation. Identifying the orthogonal complements costs $O(s)$ by the finite rank rotation between the nearby trials.

In the polar comparison basis the low matrix is
$$
 J^\dagger T_s J -
 (QT_s J)^\dagger (QT_s Q)^{-1} QT_s J + O(s^6).                   \tag{16}
$$
Indeed the low plane is the graph of a map $D$ from the trial space. Its complement equation is $QT_sJ+QT_s QD=D(J^\dagger T_sJ+J^\dagger T_s QD)$. Proximity of the planes and the inverse bound first give $D=O_{H^1}(s^2)$, then $D=-(QT_s Q)^{-1}QT_s J+O_{H^1}(s^4)$. Polar normalization by $(I+D^\dagger D)^{-1/2}$ changes a matrix of order $s^2$ by $O(s^6)$. This proves (16), also at a crossing of the two levels.

Both signed levels are nonnegative by the filling and are the two closest to zero. Contraction gives $\|T_s\psi\|\le\sqrt2 R\|\mathcal A\psi\|$, so the residuals do not reduce either by min-max. The factor $a=1+O(s)$, the first projection has radius bounded below, and its center tends to zero. Thus through leading order the unprojected dimensionless reading equals (16). For the matter estimate the integrated identity gives $s^2(\mu I+\sigma(j))(p)/6+O(s^3)$ in the first term, since $R/|S_s|=1/(4\pi R)$ and the derivative squares are $O(s^2)$ in the ball. The second term is $O(s^4)$.

## 2. Vacuum contraction

At $p$ the Sen curvature is $F_{ij}=\epsilon_{ijk}W_k$ with
$$
 W_k=\tfrac12\sigma(B_{k\cdot}-i A_{k\cdot}),\qquad
 C=\sum_k W_k^\dagger W_k .
$$
Indeed the spatial spin curvature is $R_{abij}\sigma_a\sigma_b/4$ with $R_{abij}=\langle e_a,\mathrm{Riem}(e_i,e_j)e_b\rangle$. Its double spatial dual uses $\mathrm{Scal}\,I/2-\mathrm{Ric}_3$ in dimension three. The commutator of the two $K$ terms adds $i\epsilon_{ijk}(\operatorname{cof}K)_{k\ell}\sigma_\ell/2$. Using $\operatorname{cof}K=K^2-(\mathrm{tr}K)K+((\mathrm{tr}K)^2-|K|^2)I/2$ the sum uses $\mu I-A=-A$. The derivative of $K$ contributes $(L_{jb i}-L_{ib j})\sigma_b/2$. The momentum constraint makes $B$ symmetric and symmetry of $K$ gives its zero trace.

Write $\Phi=n_kW_k$ and $U_i(n)=n_j\epsilon_{jik}W_k/2$. By the Pauli product and symmetric trace-free property,
$$
 \sigma_i U_i=-i\Phi/2,\quad
 \left\langle\sum_i U_i^\dagger U_i\right\rangle_\omega=C/6,\quad
 \left\langle\Phi^\dagger\Phi\right\rangle_\omega=C/3.
$$
Here the first expression sums over $i$. The average of the difference of the two derivative squares after removal of the radial factor is $C/6-C/12=C/12$. Integrating $\rho^4$ over $0\le\rho\le s$ and dividing by $R$ gives $J^\dagger T_s J=s^4 C/60+O(s^5)$.

On the boundary $T_s J=s^2 i\Gamma\Phi/2+O(s^3)$ by $c_a=-\Gamma\sigma_a$ and the zero radial derivative. The homogeneous linear extension $x_k W_k$ satisfies $\sigma_i\partial_i(x_k W_k)=0$ by symmetry and zero trace. Therefore on the sphere $T_0\Phi=\Phi$ by splitting radial and tangential derivatives. Since $D_\omega$ anticommutes with $\Gamma$, $T_0\Gamma\Phi=-3\Gamma\Phi$. This vector function lies entirely in the complement. The second term in (16), including the subtraction sign, is thus **positive** $s^4 C/36+O(s^5)$. The sum is $2s^4 C/45+O(s^5)$. The Pauli product gives $4C$ equal to the bracket in (15). Both the spin gain and the quadratic response correction leave this leading term unchanged.

## 3. Checking the last projection

The averaged Gauss equation and (1) give
$$
 b_*\ge 1-R^2\langle \mathrm{sec}_4(TS_s)\rangle
$$
where the tangent sectional curvature may equivalently be defined by $\mathrm{sec}_3(TS_s)+\det K_T$. In fact $b_*$ dominates $\langle |X||Y|/2\rangle$ in **any** frame by Cauchy–Schwarz and pointwise invariance of the product. Subtract $\langle \operatorname{cof}X:Y/2\rangle=1-R^2\langle \mathrm{sec}_4(TS_s)\rangle$. The difference on the right is nonnegative. For a general center the directional average of the sectional term at $p$ is $\mathrm{Scal}/6+((\mathrm{tr}K)^2-|K|^2)/6=\mu/3$. With $c_*=1$, the distance of the raw dimensionless matrix $Q_r$ from the optical center is $1/2-\mathrm{tr}(Q_r)/2+O(|Q_r|^2)$ in RMS norm. Hence the projection changes the answer by at most $O(s^3)$ in radius units, giving (14).

In the vacuum case the average of $\mathrm{sec}_4$ is $O(s^2)$ since its value at the center has zero directional mean and odd linear terms integrate to zero. We separate two possibilities.

**Anisotropic center.** Write $K(p)=kI+D$, $\mathrm{tr}D=0$, and $d(n)=D_{nn}$. In the slice frame $Z=s\,\nabla_\omega d/2+O(s^2)$ as an angular one-form (using the round metric) since $Z(v)=s K(v,n)+O(s^2)$ for angular derivatives at the unit sphere. Thus the mean-zero boost is $-s d/2+O(s^2)$. In this co-closed frame put $u=|X|/\sqrt2$, $v=|Y|/\sqrt2$. Expanding around the identity yields
$$
 u=1+s(k-d)+O(s^2),\qquad v=1-s(k-d)+O(s^2).
$$
Indeed before the boost the first-order half trace of $RK_T$ is $s(k-d/2)$. With the normalized area $L^2$ norm the exact Cauchy excess is
$$
 b_*-\langle uv\rangle
 =\tfrac12 b_*\,\|u/\|u\|-v/\|v\|\|^2
 = 4s^2 |D|^2/15+O(s^3),
$$
since $\langle d^2\rangle_\omega=2|D|^2/15$. For $D\ne0$ this positive excess dominates the order-four corrections to the projection condition.

**Isotropic center.** Now $K(p)=kI$ with any real $k$, so $\mathrm{Ric}_3=A-2k^2I$ there. We need the excess even in the pointwise estimate. Use spatial frames parallel along radii. Write $A_T^\circ$ for the trace-free part of $A$ restricted to $n^\perp$. The radial Jacobi expansion gives
$$
 Rh=I+O(s^2),\qquad (Rh)^\circ=-s^2 A_T^\circ/3+O(s^3),\qquad RK_T=skI+O(s^2),
$$
since the trace-free part of the radial curvature operator is $A_T^\circ$. Forms here are shape endomorphisms. In the slice frame,
$$
 \frac{|X||Y|-\operatorname{cof}X:Y}{2}
 =\frac{|X||Y|}{4}\left|\frac{\operatorname{cof}X}{|X|}-\frac{Y}{|Y|}\right|^2.
$$
Normalizing removes the scalar terms through second order since the first-order terms are scalar. Use $\operatorname{cof}X=(\mathrm{tr} X)I-X$. The time form cancels to order two inside the difference. The right side is $s^4|A_T^\circ|^2/9+O(s^5)$. Its average is $2s^4|A|^2/45+O(s^5)$ since $\langle |A_T^\circ|^2\rangle_\omega=2|A|^2/5$.

For the curvature correction use $\mathrm{sec}_4(TS_s)=-A(n,n)$ at the running point by the Gauss formula and the vacuum scalar constraint. The contracted Bianchi identity, momentum constraint and scalar constraint give
$$
 \nabla^i A_{ij}=K_{im}(\nabla_j K_{im}-\nabla_i K_{jm}),\qquad
 \nabla^j\nabla^i A_{ij}(p)=|B|^2 .
$$
Indeed the contracted factor multiplying $K_{im}$ is trace free in $i,m$ everywhere by momentum. At $p$ the term differentiating it vanishes by isotropy. The other term is $|L|^2-L_{imj}L_{jmi}=|B|^2$ by the curl identity. The polar area factor after removing $s^2$ is $1-s^2\mathrm{Ric}_3(n,n)/6+O(s^3)$ by the Jacobi equation. Use $\langle n_i n_j\rangle_\omega=\delta_{ij}/3$ and the three pairings divided by 15 for the fourth moment. The radial Taylor expansion in a parallel frame yields
$$
 \langle\mathrm{sec}_4\rangle=s^2\left(|A|^2/45-|B|^2/15\right)+O(s^3).
$$
The second derivatives contribute minus $(\Delta\mathrm{tr}A+2\nabla^j\nabla^i A_{ij})/30$. Symmetry of $A$ makes the two cross contractions equal without commuting derivatives. The area correction contributes $\langle A_{nn}^2\rangle_\omega/6=|A|^2/45$. The constant part of $\mathrm{Ric}_3(n,n)$ drops out. Thus
$$
 b_*\ge1+s^4\left(|A|^2/45+|B|^2/15\right)+O(s^5).
$$
For a nonzero curvature pair the last projection is inactive for sufficiently small radii. At a zero pair it changes at most the remainder of order $s^5$ in radius units. This proves (15). The calculation distinguishes recovery of local gravitational energy from exact flat vanishing. It does not imply a finite-region balance law. The modified rules (13) have the same leading terms.
