# Two low modes of the one-component Nester–Witten form

**PC-976 · Partial result for a converging inward null congruence**  
Geometrized units. The spacetime signature is $(-+++)$. Sections 1–3 give the definition and positivity theorem. Sections 4–5 test the strong-field domain and distinguish the prescription from holomorphic spinor selection. Sections 6–8 prove both four-vector limits. References and comparisons are in [sources.md](sources.md).

## 1. Domain and result

Let $S$ be a smooth connected closed oriented spacelike two-surface, with specified outside and time orientation, bounding a compact smooth spacelike region $\Omega$ with only this boundary. Use the induced spin structure. For spherical topology it is unique. For other topologies include it in the boundary data and require compatibility with the filling for the positivity assertion. Assume the region is connected and spin. Choose any future unit timelike normal $n$ and outward unit spacelike normal $s$ of $S$. The null pair $\ell=n+s,\ k=n-s$ has inner product $-2$. Write

$$
 R=\sqrt{|S|/(4\pi)},\qquad A=\theta_\ell,\qquad
 B=-\theta_k,\qquad Z_a=-\tfrac12\langle\nabla_a\ell,k\rangle .
$$

An expansion is the trace of the projected derivative of its normal. Our domain condition is **$B>0$ everywhere**. There is no sign or nonvanishing condition on $A$. Thus $AB$, the squared norm of the mean curvature vector, may pass through zero even on one surface. The formula itself needs only the surface data. The filling supplies a sufficient energy condition.

**Theorem.** The prescription below gives a Hermitian energy-momentum matrix, with an explicit frame rule, from these data. Under the dominant energy constraint on a filling it is positive semidefinite. It vanishes for a region in Minkowski spacetime. The two eigenvalues determine the energy, momentum magnitude and mass in the distinguished frame. They are continuous through spectral coincidences. The prescription agrees with the Misner–Sharp mass on spherical symmetry orbits. It applies to nonspherical surfaces in collapse, including mixed trapped and untrapped portions. On large coordinate spheres at a spatial end as in §7 and on large spheres of a smooth retarded cut as in §8, with the indicated frame alignment, its matrix tends respectively to the ADM and Bondi–Sachs four-momentum, including the dipole.

This provides a construction for the [posted question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) under the extra assumption of strict inward convergence. It leaves open surfaces where $B$ vanishes, a preferred identification of axes between unrelated surfaces, and stronger desiderata such as monotonicity. No reference isometric embedding, nonvanishing mean curvature vector, solution of a gauge equation for that vector, or exterior minimization is needed.

## 2. Definition and frame rule

Use Hermitian Pauli multiplication $\sigma_i$ in a positively oriented orthonormal three-frame, with $\sigma_i\sigma_j=\delta_{ij}I+i\epsilon_{ijk}\sigma_k$. On the boundary use $\sigma_s$ as grading, $\Pi_\pm=(I\pm\sigma_s)/2$, and the intrinsic spin connection $\nabla^S$ preserving that grading. Concretely the surface Clifford matrices are $c_a=-\sigma_s\sigma_a$ for tangent orthonormal indices $a=1,2$. The self-adjoint intrinsic Dirac operator $D_S=c_a\nabla^S_a$ exchanges the two line bundles. For a plus section $u$ set

$$
 T u=(D_S+\tfrac12\sigma(Z))u,\qquad
 q(u)=\int_S \left(\frac{2}{B}|Tu|^2-\frac{A}{2}|u|^2\right)dS,\qquad
 N(u)=\frac{1}{2\pi R^2}\int_S\frac{2}{RB}|u|^2dS. \tag{1}
$$

Here $\sigma(Z)$ uses the tangent metric dual. Quadratic forms denote also their Hermitian polarizations. The numerator is the one-component spinorial form already present in Reall, (38), up to convention. The proposal concerns the **weighted spectral selection and calibration** below.

Changing the normal pair by a boost $\ell'=e^f\ell,\ k'=e^{-f}k$ sends $(A,B,Z)$ to $(e^f A,e^{-f}B,Z+df)$. Use the same abstract intrinsic bundles, identifying $u'=e^{-f/2}u$. Since $c_a u=\sigma_a u$, $T'u'=e^{-f/2}Tu$. Both forms in (1) are invariant. In particular $f=\log(RB/2)$ gives the convenient gauge $B'=2/R$. No choice of a particular hypersurface enters the spectral calculation.

Represent $q/(4\pi)$ relative to the scalar product $N$. The form domain is $H^1$ of the plus line. Smooth coefficients, compactness, strict positivity of $B$, and the invertible chiral Dirac symbol imply a closed semibounded form by the elliptic estimate, with compact embedding into the weighted $L^2$. Equivalently in the last gauge, with $\gamma=R^{-2}g_S$ and $Z_c=Z+d\log(RB/2)$, the operator is

$$
 L=\frac R2\left(T_{\gamma,Z_c}^*T_{\gamma,Z_c}-\frac{R^2 AB}{4}\right),
 \qquad N(u)=\frac1{2\pi}\int |u|^2\,dS_\gamma . \tag{2}
$$

The adjoint here uses the normalized metric and the usual fiber metric. The one-form is kept in coordinate components when scaling. The spectrum is discrete with finite multiplicities and smooth eigensections. Take its **two lowest eigenvalues with multiplicity**, $\lambda_1\le\lambda_2$. Take all lower modes and as much of the $\lambda_2$ eigenspace as needed to form a two-plane $F$. If a tie crosses the cutoff, the choice inside the tied space is part of the frame data. The sum minimizes the trace over all orthonormal pairs by the spectral expansion. The min–max principle, locally uniform ellipticity and continuity of the forms in $H^1$ give continuity of the ordered eigenvalues for smooth deformations with $B>0$.

A spatial frame is an $N$-unitary map $J:\mathbb C^2\longrightarrow F$. Define
$$
 M=J^*LJ= E I-\mathbf P\cdot\boldsymbol\sigma,\quad
 E=\tfrac12(\lambda_1+\lambda_2),\quad
 |\mathbf P|=\tfrac12(\lambda_2-\lambda_1),\quad
 m_{\rm ql}=\sqrt{\det M}=\sqrt{\lambda_1\lambda_2}. \tag{3}
$$
Here $L$ denotes the form operator in whichever normal gauge is in use. The mass formula is used for a nonnegative matrix. Components are $P_i=-\mathrm{tr}(M\sigma_i)/2$. A unitary frame change rotates the components by conjugation, its central phase acting trivially. A further observer with spin transformation $G\in SL(2,\mathbb C)$ reads $G^\dagger M G$, the Lorentz frame rule on Hermitian matrices. The determinant is invariant. This external observer choice is distinct from a pointwise change of normal gauge, already eliminated in (1).

For a prescribed pair of reference sections, written $U:\mathbb C^2\to H^1_+$, let $\mathcal P$ be orthogonal projection onto $F$ in $N$. For independent projected sections use the positive polar normalization
$$
 J=\mathcal P U\,(U^*\mathcal P U)^{-1/2}. \tag{4}
$$
All stars involving this projection use $N$. Transform reference sections along with the normal gauge. If a proposed pair loses rank one can always use two independent eigenvectors, or project a dense list of smooth sections and keep independent images. At ties one can likewise pick the needed subspace by projection onto the tied eigenspace. This gives values on every surface in the stated domain, without assuming two everywhere independent local spinor fields. At a tie crossing the cutoff we make no continuity assertion for chosen axes. Energy, mass and momentum magnitude need no reference pair. A direction relative to external axes does require calibration. Sections 6–8 use natural asymptotic reference sections fixed before solving the spectral problem.

## 3. The energy condition and the flat case

For the proof take $n$ to be the future normal of $\Omega$, $s$ its outward conormal with the index raised, and write $g$ for the three-metric. Use
$$
 K_{ij}=\langle\nabla_i n,e_j\rangle,\quad h_{ab}=\langle\nabla_a s,e_b\rangle,\quad
 H=\mathrm{tr}\,h,\quad A=H+\mathrm{tr}_S K,\quad B=H-\mathrm{tr}_S K,\quad Z_a=K_{as}.
$$
Thus $K$ has the expansion-positive sign. Put $\pi=K-(\mathrm{tr}_g K)g$, $\mu=(\mathrm{Scal}_g+(\mathrm{tr}_g K)^2-|K|^2)/2$, $j=\mathrm{div}_g\pi$. Assume $\mu\ge |j|$ on $\Omega$. Use the two-component connection and operator
$$
 \mathcal D_i=\nabla_i^g+\tfrac12 K_{ij}\sigma_j,\qquad
 D^K=\sigma_i\mathcal D_i=\sigma_i\nabla_i^g+\tfrac12\mathrm{tr}_g K .
$$
For a spinor $\psi$ set $F^i=\operatorname{Re}\psi^\dagger(\mathcal D_i-\sigma_i D^K)\psi$ in an orthonormal frame. The identity is
$$
 \mathrm{div}\,F=|\mathcal D\psi|^2-|D^K\psi|^2+
 \tfrac12\psi^\dagger(\mu I+\sigma(j))\psi . \tag{5}
$$
Indeed at $K=0$ the spin curvature term is $\mathrm{Scal}_g/4$ by the Lichnerowicz identity, with $(\sigma\cdot\nabla^g)^2=\nabla^i\nabla_i-\mathrm{Scal}_g/4$. The change in $F$ is $\pi_{ij}\psi^\dagger\sigma_j\psi/2$. Its divergence gives the cross terms of the squares and the $j$ term. The pure $K$ terms cancel since $|\mathcal D\psi|^2-|D^K\psi|^2$ contributes $(|K|^2-(\mathrm{tr}_g K)^2)|\psi|^2/4$ there.

Write $\psi|_S=u+v$ in the two gradings. From
$\nabla^g_a=\nabla^S_a-\tfrac12 h_{ab}\sigma_s\sigma_b$ and the symmetry of $h$, the integrated flux is
$$
 \begin{aligned}
 \int_S F^s\,dS
 &=\int_S\left(2\operatorname{Re}v^\dagger Tu-\tfrac A2 |u|^2-\tfrac B2|v|^2\right)dS\\
 &=q(u)-\int_S \tfrac B2\left|v-\tfrac{2}{B}Tu\right|^2dS . \tag{6}
 \end{aligned}
$$
In particular the first line uses the intrinsic Dirac pairing integrated on a closed surface. The extrinsic $K$ contribution before the split is $\pi_{sj}\psi^\dagger\sigma_j\psi/2$.

For completeness the boundary problem $D^K\psi=0$, $\Pi_+\psi=u$ has a unique smooth solution for every smooth $u$. Here are the Fredholm and kernel checks. For any nonzero tangential frequency the decaying half-space solutions have boundary values in one eigenline of $i\sigma_s\sigma(\xi)$, which anticommutes with $\sigma_s$. Projection to either grading maps the line isomorphically. This is the local complementing condition. The compact elliptic boundary theorem (Bär–Ballmann, see sources) gives Fredholmness, adjoint regularity and smoothness for smooth data. A homogeneous solution has $u=0$. Equations (5)–(6) give a nonnegative bulk integral equal to $-\int_S B|v|^2/2$. Hence the whole trace vanishes and the solution is $\mathcal D$-parallel, so vanishes everywhere. Green's pairing uses $\sigma_s$, so the adjoint homogeneous condition is $v=0$ for $-D^{-K}$. For $-K$, the plus diagonal cost is now $B/2>0$ and the dominant energy constraint is unchanged. The same argument kills the cokernel. Extend the prescribed trace smoothly and correct the interior inhomogeneity with the homogeneous boundary inverse.

For that solution (5)–(6) give $q(u)\ge0$, hence $L\ge0$ by density. A zero mode forces $\mathcal D\psi=0$. Conversely a parallel spinor obeys the boundary equation $Tu=Bv/2$ by taking the minus part of $(\mathcal D_s-\sigma_sD^K)\psi=0$. Equation (6) then gives $q(u)=0$. Thus the kernel consists precisely of the plus traces of parallel spinors, and the trace map is injective by the kernel argument.

On any such filling in Minkowski spacetime the two independent constant spacetime Weyl spinors restrict to parallel spinors for this connection (take the chirality with the displayed sign of $K$). This follows also from the spin Gauss formula, with the normal boost generators $\sigma_i/2$. Both low eigenvalues vanish, including on nonround surfaces and on bent spacelike slices. Conversely $M=0$ gives a parallel basis and zero curvature for this connection. In a spin frame the intrinsic curvature is skew Hermitian, the commutator of two $K$ terms is skew Hermitian, and the antisymmetrized covariant derivative of $K$ multiplies Hermitian matrices. Their vanishing gives the flat Gauss and Codazzi data on the filling. We do not infer spacetime flatness beyond those data. Zero determinant alone requires just one zero mode.

## 4. Calibration and trapping

Let $\omega$ be the unit round metric and $x$ the outward unit vector. On the round sphere in a Cartesian spin trivialization the two low plus modes are
$$
 u_\chi=\Pi_+(x)\chi,\quad v_\chi=\Pi_-(x)\chi,\quad
 \Pi_\pm(x)=\tfrac12(I\pm x\cdot\sigma),\quad
 D_\omega u_\chi=v_\chi,\quad D_\omega v_\chi=u_\chi . \tag{7}
$$
Indeed the Euclidean Gauss formula gives $\nabla^\omega_a\chi=-c_a\chi/2$ for a constant spinor. To check the gap, in the same trivialization $D_\omega=\sigma\cdot\mathcal L+I$ with $\mathcal L=-i x\times\nabla$. On degree $l$ harmonics the identity $(\sigma\cdot\mathcal L)^2=\mathcal L^2-\sigma\cdot\mathcal L$ gives eigenvalues $l,-l-1$ for $\sigma\cdot\mathcal L$. Its trace there is zero, giving multiplicities $2l+2,2l$. Grading exchanges opposite Dirac eigenvalues. Thus the plus square has eigenvalues $k^2$ of multiplicity $2k$ for integers $k\ge1$. The pair (7) is normalized in $N$ at $B=2/R$ since $\int \Pi_+\,d\omega=2\pi I$.

On a symmetry sphere one can take $Z=0$ and $A,B$ constant, and $R^2 AB/4=\langle\nabla R,\nabla R\rangle$ by the two null derivatives of area. Equation (2) gives
$$
 M=\tfrac R2(1-\langle\nabla R,\nabla R\rangle)I .
$$
The next level is $3R/2$ above it regardless of the sign of $A$. On a spatially flat contracting dust slice, use physical distance as radial coordinate and $K=-a g$, $a>0$. Here $\mu=3a^2$, $j=0$, $B=2/R+2a$, $A=2/R-2a$, so $m_{\rm ql}=a^2R^3/2$. This includes trapped spheres and the marginal sphere at $R_0=1/a$. In the time-dependent dust solution $a$ changes with the slice. Replace the marginal sphere on that slice by the radial graph $R_0(1+\delta Y)$ for a nonzero real degree-two harmonic $Y$. The Euclidean mean curvature variation is $-(\Delta_\omega+2)Y/R_0=4Y/R_0$ (differentiate the metric and outward normal of the graph). Thus $A$ changes sign on a single surface for small nonzero $\delta$, while $B$ stays uniformly positive. The gap and positivity of both low values persist by continuity. This is a regular regime of (1) even where the mean-curvature normal becomes null.

**Nonround marginal spheres.** When $A=0$ identically and $S$ is topologically a sphere, both low eigenvalues are strictly positive without any perturbative restriction on the shape or on $Z$. Use (2), decompose $Z_c=df+*dh$ by Hodge decomposition and orient the tangent frame by $(e_1,e_2,s)$. Since $\sigma(*dh)u=i\sigma(dh)u$ for plus sections,
$$
 T_{\gamma,Z_c}u=e^{-(f+ih)/2}D_\gamma^+(e^{(f+ih)/2}u).
$$
Uniformize $\gamma=e^{2w}\omega$ after a diffeomorphism. Under the spin identification $D_\gamma v=e^{-3w/2}D_\omega(e^{w/2}v)$, obtained by the conformal connection formula. In the squared norm the numerator acquires $e^{-w}$ and the denominator $e^w$ on the round spinor. Applying (7) and the round gap gives
$$
 \lambda_1 \ \ge\ \tfrac R2\exp(-\operatorname{osc} f-2\max w)>0. \tag{8}
$$
Here the estimate can depend on the chosen uniformization. The operator itself does not. The phase also shows that adding a coexact one-form on a sphere to $Z_c$ alone cannot change the eigenvalues. Thus some connection information is lost, as is to be expected for four numbers.

## 5. Two finite-surface tests

**A difference from the Dougan–Mason choice.** Fix the Euclidean unit ball at $K=-g$, where $A=0$, $B=4$ and the constraint is strict. Put $Y=(3x_3^2-1)/2$. In a collar of the boundary prescribe
$$
 g_\epsilon=dr^2+r^2\exp(\epsilon F(r)Y/2)\omega,\qquad
 K_\epsilon=-g_\epsilon+\tfrac{\epsilon}4 G(r)Y(g_\epsilon-dr^2)
$$
with smooth $F,G$ supported away from the center, $F(1)=0$, $F'(1)=G(1)=1$. Extend by the initial data near the center. The boundary metric stays round, $h$ stays pure trace, $H=2+\epsilon Y/2$, $\mathrm{tr}_S K=-2+\epsilon Y/2$, and $Z=0$. Thus $B=4$, $A=\epsilon Y$ and both shears vanish. The constraint remains strict for sufficiently small $|\epsilon|$ by compactness. These are also spacetime surface data, for instance by extending $g_\epsilon$ in Gaussian time with derivative $2K_\epsilon$ at time zero. Only the initial constraint is used.

After the constant boost to $B'=2$ we have
$$
 L_\epsilon=L_0-\epsilon Y/2,\qquad L_0=(D_\omega^+)^*D_\omega^+/2.
$$
In the usual Dougan–Mason equations as written in Reall (38)–(41) (the uncharged, unrenormalized form), the selecting equation and its normalization remain the same for the whole family. The two independent solutions on the plus side are the round lowest modes, up to the spinor convention. Indeed, the zero-shear equation is a repeated spin-weight derivative from weight $1/2$ through $-1/2$ to $-3/2$, or its conjugate. Its coefficient in absolute value is proportional to $(j+1/2)\sqrt{(j-1/2)(j+3/2)}$ in spin $j$, by the two angular momentum ladder coefficients. Equivalently the round projected constants solve it and their reconstructed spinor determinant is nonzero. The matrix of $Y$ on the low space is zero by (7) and harmonic orthogonality. Hence in that prescription the momentum matrix in a fixed normalized basis, and in particular its determinant, is independent of $\epsilon$.

In (2) **both** low eigenvalues fall below $1/2$ for every sufficiently small nonzero $\epsilon$. In fact $Yu$ is orthogonal to the low space for any low mode $u$, and $\|Yu\|_N^2=\|u\|_N^2/5$ by (7). Set $w=u+t\epsilon Yu$. Then
$$
 \langle w,(L_\epsilon-1/2)w\rangle_N=
 \epsilon^2\left[t^2\langle Yu,(L_0-1/2)Yu\rangle_N-t\|Yu\|_N^2\right]
 -\tfrac12 t^2\epsilon^3\langle Yu,Y^2u\rangle_N .
$$
The first inner product is $3\|u\|_N^2/5$ by the product rule for the Laplace-type operator $2L_0$ (its extra term is $\int |dY|^2 |u|^2 d\omega/(2\pi)$ before division by two). For $t=1/6$ the square bracket is $-\|u\|_N^2/60$ and the last term has magnitude at most $|\epsilon|^3\|u\|_N^2/360$. The trial space has dimension two. The min–max principle proves the assertion. At zero perturbation the usual spherical value is $1/2$, so the spectral mass genuinely differs. This test also rules out any formula depending only on the mean and dipole of $A$ in this class.

**A vector test on a marginal sphere.** Keep the unit Euclidean metric and now change only $K$ by adding $\tau G(r)(dr\otimes dx_3+dx_3\otimes dr)$, where $x_3$ on the collar is the third component of the *unit* radial direction. Again the constraint stays strict. Now $Z=\tau\,dx_3$ on the sphere and $A=0,B=4$ are unchanged. Use (4) on the round plus modes in the gauge $B'=2$. For a spinor $\chi$ let $\xi_i=\chi^\dagger\sigma_i\chi$. Differentiating (1) with (7) gives
$$
 \chi^\dagger M'(0)\chi=
 \frac1{4\pi}\int \operatorname{Re}v_\chi^\dagger\sigma(dx_3)u_\chi\,d\omega
 =\frac1{8\pi}\int \nabla x_3\cdot\nabla(\xi\cdot x)\,d\omega=\xi_3/3 .
$$
The differentiated orthonormal frame contributes zero because the unperturbed operator is scalar on the isolated pair. Smooth dependence follows from the resolvent on a contour around that pair, or from the projection estimate in §6 applied after subtracting $I/2$. Thus $P_3=-\tau/3+O(\tau^2)$, with the other two components zero to first order. This tests that the construction need not produce a scalar matrix even at a marginal surface.

## 6. A two-mode reduction with an error estimate

Here $r$ is a large coordinate radius, $R/r\to1$, $b=RB/2$, $c=RA/2$, and $T_\gamma=T_{\gamma,Z}$ in the original normal gauge. The dimensionless form and norm are
$$
 a(u)=\frac{q(u)}{4\pi R}=\frac1{4\pi}\int (b^{-1}|T_\gamma u|^2-c|u|^2)dS_\gamma,\qquad
 N(u)=\frac1{2\pi}\int b^{-1}|u|^2dS_\gamma. \tag{9}
$$
Identify the normalized sphere with the unit round sphere and its spinors by an oriented frame isometry (the positive symmetric frame map, up to a small rotation, with its spin lift). Assume in this identification
$$
 \|\gamma-\omega\|_{C^1}+\|b-1\|_\infty+\|c-1\|_\infty+\|Z\|_\infty=O(1/r).
$$
Take trial spinors $U\chi,V\chi$ within $O(1/r)|\chi|$ in $H^1$ of $u_\chi,v_\chi$ of (7), respecting grading. Let $\Phi(U\chi,V\chi)$ be the integrated boundary expression in the first line of (6), defined by surface data even if no filling is used. We claim that for (4),
$$
 \chi^\dagger M\chi=\frac1{4\pi}\Phi(U\chi,V\chi)+O(1/r)|\chi|^2. \tag{10}
$$

Indeed $a-a_0=O(1/r)$ as forms on $H^1$ and $N-N_0=O(1/r)$ as forms on $L^2$, where subscript zero denotes the unit round values with $b=c=1$, $Z=0$. These estimates follow from the first-order coefficients and the spin connection in the frame map. There is no derivative of $b$ here. The round $a_0$ has kernel (7) and gap $3/2$ in $N_0$. Also $a_0+C N_0$ controls the $H^1$ norm squared for fixed sufficiently large $C$. Thus the perturbed shifted forms are bounded above and below by $1\pm O(1/r)$ times the round shifted form. Min–max gives two eigenvalues $O(1/r)$ and a third at least $1$ for large $r$, all for (9). On the orthogonal complement of the pair, $a$ therefore controls the full $H^1$ norm squared uniformly.

Write $h=(1-\mathcal P)U\chi$. Spectral orthogonality gives
$$
 C_0\|h\|_{H^1}^2\le a(h,h)=a(U\chi,h)
 \le C_1 r^{-1}|\chi|\|h\|_{H^1}
$$
with $C_0>0$, using the round kernel property in the last step. Removing $h$ costs $O(r^{-2})|\chi|^2$ in $a$. The Gram matrix in (4) is $I+O(1/r)$, so the polar normalization costs only $O(r^{-2})$ in the restricted form, itself $O(1/r)$. Finally $V\chi-b^{-1}T_\gamma U\chi=O(1/r)|\chi|$ in normalized $L^2$ by (7). The square in (6) divided by $4\pi R$ costs $O(r^{-2})|\chi|^2$. Multiplying back by $R$ proves (10). This argument works with a vanishing limiting dipole, since no denominator involves the splitting of the two low eigenvalues.

## 7. Spatial infinity

Take coordinate spheres $|y|=r$ in an asymptotically Cartesian initial slice with $g_{ij}=\delta_{ij}+d_{ij}$, $d=O_2(r^{-1})$, $K=O_1(r^{-2})$, assuming the ADM integrals converge. The subscript counts derivatives gaining one power each. Use the normal of that slice and its outward sphere normal. The normalized angular metric differs from $\omega$ by $O(1/r)$ in $C^1$, $R=r+O(1)$, $H=2/r+O(r^{-2})$, and $Z=O(1/r)$ in angular components. The hypotheses of (9) hold. Take constant spin components $\chi$ in the positive symmetric Cartesian orthonormal frame
$e_i=\partial_i-\tfrac12d_{ij}\partial_j+O_1(r^{-2})$. Use its two projections for $U,V$. The unit sphere normal in that frame is $y/r+O(1/r)$ with the same angular derivative control. A small rotation taking one normal to the other and the symmetric tangential identification give the trial control of §6. The spin lift is selected near the identity relative to the Cartesian identification.

Here $\Phi$ can be evaluated with any extension of the two-component boundary spinor, since its normal derivative cancels. The change due to $K$ is exactly $\pi_{sj}\xi_j/2$ in the orthonormal frame as in (5). For the Riemannian part, write $\omega_{ij}(e_a)=g(\nabla_{e_a}e_i,e_j)$. To first order
$$
 \nabla^g_{e_a}\chi=-\tfrac14\omega_{ij}(e_a)\sigma_i\sigma_j\chi,\qquad
 \omega_{ij}(e_a)=\tfrac12(\partial_i d_{aj}-\partial_j d_{ai})+O(r^{-3}).
$$
Contract with $-\sigma_s\sigma_a$ for $a$ tangent. The Hermitian part of $\sigma_k\sigma_a\sigma_i\sigma_j$ is
$(\delta_{ka}\delta_{ij}-\delta_{ki}\delta_{aj}+\delta_{kj}\delta_{ai})I$. At each point use a constant rotation to put the leading normal on one axis. The result is $-\sum_{a\perp s}\omega_{sa}(e_a)|\chi|^2/2$ to leading order. Hence, writing $\nu=y/r$,
$$
 F^s=\tfrac14(\partial_i d_{ij}-\partial_j d_{ii})\nu^j|\chi|^2
 +\tfrac12\pi_{ij}\nu^i\xi_j+O(r^{-3})|\chi|^2 .
$$
Replacing $dS$ by the Euclidean area in these leading terms costs $O(r^{-1})$ in the integral. With the expansion-positive $K$, use
$$
 E_{\rm ADM}=\lim\frac1{16\pi}\int (\partial_i d_{ij}-\partial_j d_{ii})\nu^j\,dS_0,\qquad
 (P_{\rm ADM})_j=-\lim\frac1{8\pi}\int\pi_{ij}\nu^i\,dS_0 .
$$
In the convention with second form $-\langle\nabla_i n,e_j\rangle$ the latter is the usual positive-sign flux of the trace adjustment. Equation (10) and polarization now give $M\to E_{\rm ADM}I-\mathbf P_{\rm ADM}\cdot\sigma$.

## 8. Null infinity

Use the Bondi–Sachs convention of Chen–Wang–Yau, (1.1). On large spheres of a fixed smooth retarded cut $u_0$ take
$$
 ds^2=-UV\,du^2-2U\,du\,dr+
 g_{ab}(dx^a+W^a du)(dx^b+W^bdu),\qquad \det g_{ab}=r^4\det\omega .
$$
Here $U,V$ are metric functions local to this section. Assume
$$
 \gamma_{ab}=r^{-2}g_{ab}=\omega_{ab}+C_{ab}/r+O(r^{-2}),\quad
 U=1+O(r^{-2}),\quad V=1-2m/r+O(r^{-2}),\quad
 W^a=w^a/r^2+O(r^{-3})
$$
with smooth angular coefficients and remainders controlled also after up to two angular derivatives and one $r\partial_r$ derivative. These are smooth Bondi falloffs. The determinant condition holds in a neighborhood and gives $\operatorname{tr}_\omega C=0$, $R=r$ and $dS=r^2d\omega$. No vanishing shear or news is assumed. Use
$$
 \ell=\partial_r,\qquad k=\tfrac2U(\partial_u-W^a\partial_a-(V/2)\partial_r).
$$
These are normal null vectors of inner product $-2$. Differentiating the area using the Lie derivative, and evaluating $\langle\nabla_a\partial_r,k\rangle$ by the metric derivatives, gives
$$
 A=2/r,\qquad B=\tfrac2U(V/r+\operatorname{div}_\omega W),\qquad
 Z_a=\frac{\partial_a U-g_{ab}\partial_r W^b}{2U}.
$$
Indeed the tangential shift contributes $-\operatorname{div}_\omega W$ to the expansion before the factor $2/U$, and the contraction inside the connection is $(-\partial_a U+\partial_r(g_{ab}W^b)-W^b\partial_r g_{ab})/U$. Thus
$$
 b=1+(-2m+\operatorname{div}_\omega w)/r+O(r^{-2}),\qquad
 c=1,\qquad Z=w^\flat/r+O(r^{-2}) \tag{11}
$$
where the musical isomorphism uses $\omega$. In particular $B$ is positive eventually. Use the spin lift of the symmetric angular frame isometry to transport the round pair (7). This fixes the calibration without knowledge of $m$.

We detail the cancellation of the first variation of the angular Dirac term in $\Phi$. On the fixed round spin bundle an orthonormal frame changes by $-C_{ab}e_b/(2r)$ to first order. Thus on the transported full spinor the principal change in $D_\gamma$ is $-C_{ab}c_a\nabla^\omega_b/(2r)$. The remaining connection change is a sum of real multiples of $c_a c_1 c_2/r$, because in dimension two a spin connection matrix is a real multiple of $c_1 c_2$. Each product here is a skew-Hermitian Clifford vector, so its expectation has zero real part. All unlisted terms on the fixed smooth trials are $O(r^{-2})$. Since $\nabla^\omega_b\chi=-c_b\chi/2$, the principal term reduces to $-(\mathrm{tr}_\omega C)\chi/(4r)=0$. Closed-surface self-adjointness and the grading identify the integrated full Dirac term with the two cross terms of the chiral pair. There is no area variation. This proves the stated cancellation including the connection terms.

The leading round integral is zero by (7). With $p(x)=\xi\cdot x$ we have $|v_\chi|^2=(|\chi|^2-p)/2$ and
$\operatorname{Re}v_\chi^\dagger\sigma(w)u_\chi=w\cdot\nabla p/2$ by the Pauli identity for the tangential part of $\xi$. Substituting (11) in (6), where the dimensionless integrand is multiplied by $r$, gives
$$
 \begin{aligned}
 \Phi&=\int_{\mathbb S^2}
 \left[(2m-\operatorname{div}w)\frac{|\chi|^2-p}{2}
 +\frac12 w\cdot\nabla p\right]d\omega+O(r^{-1})|\chi|^2\\
 &=\int_{\mathbb S^2}m(|\chi|^2-p)d\omega+O(r^{-1})|\chi|^2 .
 \end{aligned}
$$
The two shift terms cancel by integration by parts for **every** $w$. This cancellation tests the sign of the normal connection. With (10) this proves the matrix limit
$$
 M=\frac1{4\pi}\int_{\mathbb S^2}m(x)(I-x\cdot\sigma)\,d\omega+O(r^{-1})
 = E_{\rm B} I-\mathbf P_{\rm B}\cdot\sigma+O(r^{-1}) .
$$
Both limits hold in a fixed asymptotic frame and hence in any fixed Lorentz transform of that frame by (3). At infinity only the sphere data are needed for the comparison. No global spinor solution on a noncompact end was assumed. The mass limit follows by continuity wherever the determinant is nonnegative.

## 9. Independent small-sphere normalization check

The proof of (10) with a dimensionless perturbation $\eta$ instead of $1/r$ gives an absolute error $O(R\eta^2)|\chi|^2$ in the physical matrix, provided both the trial and the form estimates use $\eta$. This also gives a local check with a different length scale.

Choose a point $p$ and a timelike observer there. Use a smooth spacelike slice with that normal and $K(p)=0$, for instance the local exponential image of the spacelike three-plane at $p$. On geodesic spheres of intrinsic radius $r\downarrow0$ use the symmetric orthonormal frame of spatial normal coordinates, aligned with the observer axes at $p$. Then $g_{ij}=\delta_{ij}+O(r^2)$, $\partial g=O(r)$, $K=O(r)$, $R=r+O(r^3)$ and $H=2/r+O(r)$. In angular coordinates $Z=O(r^2)$, the normalized metric is round up to $O(r^2)$ in $C^1$, and $b,c=1+O(r^2)$. The constant Cartesian-component trials projected to the sphere obey the trial estimates with $\eta=r^2$, by the same frame comparison as in §7. In particular $B>0$ and the replacement error is $O(r^5)$.

Apply (5) to this constant-component spinor in the ball. Its covariant derivative and Dirac derivative are $O(r)$ in the entire ball. Their squared terms integrate to $O(r^5)$. The curvature term has constant term $(\mu(p)|\chi|^2+j(p)\cdot\xi)/2$ and a linear term integrating to zero against Euclidean volume on the centered ball. The volume density is $1+O(r^2)$. Consequently
$$
 M=\frac{r^3}{6}(\mu(p)I+\sigma(j(p)))+O(r^5).
$$
Under the Einstein equation with zero cosmological constant, the constraint convention used here gives $\mu=8\pi T(n,n)$ and $j_i=8\pi T(n,e_i)$. Thus to first order in volume the energy density is $T(n,n)$ and the spatial momentum density is $-T(n,e_i)$ in the prescribed observer frame. This uses the indicated family of small spheres. It does not identify the coefficient at order five in vacuum.

## 10. Boundaries of the result

The strict inward convergence is essential to the stated reduction. When $B$ degenerates, division in (1) and the boundary inverse argument require separate analysis. Even a single surface whose other expansion changes sign is allowed. Positivity uses a regular one-boundary filling satisfying the dominant energy constraint. Additional inner boundaries require their own conditions. Frame calibration is necessary to compare the directions of momenta. No theorem on uniqueness among quasi-local masses, small-sphere coefficients, angular momentum, all foliations of infinity, a Penrose inequality or universal suitability for every topology and observer is asserted. All computations underlying the theorem are analytic. The accompanying programs test signs, normalization, finite examples and sensitivity to deliberately altered terms.
