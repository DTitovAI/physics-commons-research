# Gauging mixed polynomial shifts of a charged scalar, including divergence variations

## 1. What the construction covers

[PC-1474](https://openrsi.foundation/openrsi-physics/commons/p/PC-001474/) asks for charged matter with variable amplitude for inhomogeneous polynomial shifts, and for construction and coupling when the global change of the density is a total derivative. Work locally in flat space and time, with ordinary commuting derivatives. A density is a smooth function of finitely many field derivatives, including the field itself. Write $\equiv$ for equality up to a local spacetime divergence. When passing to actions require boundary conditions that kill that divergence. Infinitesimal statements refer to the connected symmetry. There is no global assertion about winding, identifications of compact gauge fields, or quantum anomalies.

Use any nonzero finite-dimensional real polynomial space $V$ stable under spatial translations, $L=\max_{P\in V}\deg P$. Then $1\in V$ and derivatives preserve $V$. No separate degree components of a polynomial are assumed to belong to $V$. The ungauged transformation is $\Phi\mapsto e^{iP(x)}\Phi$. Time-independent shifts are the global symmetries under consideration. Write $D_a$ for generators of the spatial ideal
$$
 I=\{q\in\mathbb R[\xi]:q(\partial)P=0\text{ for all }P\in V\}.
$$
Use the same letter for a symbol and its operator. Take
$$
 \Phi\mapsto e^{i\alpha(x,t)}\Phi,\qquad
 A_0\mapsto A_0+\partial_t\alpha,\qquad A_a\mapsto A_a+D_a\alpha. \tag{1}
$$
These are multipole potentials. In the regular charged theory below no extra scalar compensator or ordinary spatial vector potential is needed.

**Results.** Section 2 constructs explicit polynomial charged covariants of arbitrary mixed order. Sections 3–4 give a finite prescription to gauge **every** smooth finite-order density on the full complex field with global variation a divergence. It preserves polynomiality for polynomial input and is regular at field zeros. Section 5 exhibits a density with a nonzero boundary variation for a genuinely mixed generator. Section 6 treats the different situation of a phase chart excluding zeros, including an obstruction for the minimal sources and a general extension with a second phase.

## 2. Constructing the operators and polynomial matter

Pair $q$ with $P$ by $q(\partial)P(0)$. By translation stability the annihilator at one point is the full ideal above. In particular we may take a basis of the annihilator among symbols of degree at most $L+1$. Every higher monomial is a multiple of a degree-$(L+1)$ monomial. This prescription uses simultaneous coefficients of all degrees. No generator has a constant term. The joint kernel of these derivatives on a connected open set is exactly $V$, because all derivatives of order $L+1$ must vanish and the remaining pairing has double annihilator $V$ on polynomials through degree $L$.

For any generator $D_a$ of maximum order $m$, set
$$
 C_a=\Phi^m\big(D_a\log\Phi-iA_a\big). \tag{2}
$$
This notation denotes a polynomial. For an ordered list of $j\ge1$ derivative labels, expand
$$
 \partial_{i_1}\cdots\partial_{i_j}\log\Phi
 =\sum_{\pi}(-1)^{|\pi|-1}(|\pi|-1)!\,
 \Phi^{-|\pi|}\prod_{B\in\pi}\partial_{i_B}\Phi ,
$$
summing over partitions of the $j$ positions, with all derivatives of a block acting on one factor. This follows by differentiating, adding a label to a block or creating a singleton. Multiplication by the **same** $\Phi^m$ for every $j\le m$ clears all denominators. On a local branch off the zero set (1) gives $C_a\mapsto e^{im\alpha}C_a$. The identity extends to arbitrary jets by polynomial continuity, including zeros. Merely adding separately cleared terms with different charges would fail.

For example use the density
$$
 |(\partial_t-iA_0)\Phi|^2-\sum_a g_a|C_a|^2-U(|\Phi|^2),\qquad g_a>0 .
$$
All amplitudes are permitted. At constant amplitude $R>0$ the spatial terms are $R^{2m}|D_a\theta-A_a|^2$ for $\Phi=R e^{i\theta}$. In particular, with all sources zero, a phase shift preserving the density for arbitrary fields must annihilate every $D_a$ in the sense $D_a P=0$, as seen on an initially constant field. Time independence also follows by testing the time kinetic reading separately. The desired spatial symmetry is therefore realized without requiring either component of a mixed shift separately. Gauge-sector terms can be built from $\partial_t A_a-D_a A_0$ and any operator relation $\sum_a F_a D_a=0$, giving the invariant $\sum_a F_a A_a$.

## 3. A finite substitution for any strictly invariant density

At a spacetime point put all field Taylor coefficients through total order $s$ in $J^s\Phi$. This is an element of a truncated polynomial ring in local displacements $(h,\tau)$. For a phase jet let $W_s$ be the restrictions of time-independent $P\in V$ to this ring. Translation stability makes the subspace independent of the base point.

Take a basis of **linear tests** annihilating $W_s$ in derivative coordinates and assemble them as a map $F$. The kernel is precisely $W_s$. A test containing time derivatives can have its time part written as a multiple of $\partial_t$. Its purely spatial part belongs to $I$ by Section 2, even when $s<L$. Thus, with $D_0=\partial_t$, write each row
$$
 F_b=\sum_{a\ge0} H_{ba}(\partial)D_a.
$$
This is constructive. One can include all low-order basis rows as generators, and express higher monomials by factoring out order $L+1$. Redundant generators may be removed using polynomial identities. The identity is on symbols before evaluation. Cancellations of higher derivatives are allowed.

Form $b(A)_b=\sum_a H_{ba} A_a$ at the point. Choose a fixed linear right inverse $R$ for $F$ onto the row-value space, possible by row independence. Its output can have constant coefficient zero since constants belong to $W_s$. Set $\ell(A)=R b(A)$. For an arbitrary source, including one with nonzero field strengths, replace the entire matter jet by
$$
 J^s\Phi\longmapsto \exp(-i\ell(A)) J^s\Phi \pmod{(h,\tau)^{s+1}} . \tag{3}
$$
The exponential is a finite polynomial because the constant coefficient of $\ell$ is zero. Under (1), $\ell$ gains $RF J^s\alpha$, so the dressed jet is transformed by the residual phase $(1-RF)J^s\alpha\in W_s$. At each point this is the jet of a genuine global shift. Therefore evaluation of any strictly invariant density on (3) is exactly gauge invariant. Use conjugate substitution on conjugate variables. This is substitution in the complete list of arguments of the density, without assuming the dressed jet is the jet of a single field on a neighborhood. At $A=0$ it returns the original density. Different splittings may give different invariant couplings.

## 4. Global invariance up to a divergence on the full charged field

Assume now that the density $L_0$ is smooth on the whole finite jet space, in particular on the segments to the zero field. Regard the charged field as a real two-vector $q$. Write $U_P(x)$ for rotation through $P(x)$ and $E(L_0)$ for its Euler derivative with respect to $q$. If $L_0[U_P q]-L_0[q]$ is a divergence, varying by an arbitrary compactly supported field increment and integrating by parts gives
$$
 U_P^t E(L_0)[U_P q]=E(L_0)[q]. \tag{4}
$$
The derivatives of the position-dependent rotation are already inside the evaluated Euler derivative. The adjoint outside is multiplication since the field transformation is pointwise.

Differentiate $L_0[\lambda q]$ in $\lambda$ and move derivatives of the increment $q$ onto their coefficients by the product rule. Integration in $\lambda$ yields the radial variational formula
$$
 L_0[q]= L_0[0] +\int_0^1 q^t E(L_0)[\lambda q]\,d\lambda
                  +\partial_\mu B^\mu[q]. \tag{5}
$$
For an explicit boundary current, for each derivative word $i_1\cdots i_j$ with coefficient $a=\partial L_0/\partial q_{i_1\ldots i_j}$ evaluated at the scaled jet, iterate
$a\,\partial_i w=\partial_i(aw)-(\partial_i a)w$ in order, adding each displayed divergence with its current sign before integrating in $\lambda$. Choose one word per multi-index and sum over components. This proves (5) without needing an inverse variational theorem. It is the radial construction familiar from [Voicu and Krupka](https://arxiv.org/abs/1406.6646).

The first two terms on the right are **strictly** invariant by (4) because scaling commutes with the action. Apply (3) to that representative, of order at most twice the original order in matter. If equality to the original density at zero source is desired, restore the unchanged divergence in (5). This gives local invariance up to a divergence for arbitrary $\alpha$. Polynomial inputs need only integration of ordinary powers of $\lambda$. Conversely, all such densities can be generated by taking strictly invariant representatives and adding divergences. A direct finite method at a given order and polynomial degree is to impose the infinitesimal strict invariance equations on polynomial coefficients for a basis of $V$. They are linear and exponentiate since the group is connected. Divergences can be produced by the product rule. Thus in this regular class there is no intrinsically non-strict term modulo local divergences.

## 5. Explicit mixed symmetry and a nonzero boundary variation

Take
$$
 V=\operatorname{span}\{1,x,y+x^2/2\},\qquad
 D=\partial_y-\partial_x^2,\quad D_2=\partial_x\partial_y,\quad D_3=\partial_y^2.
$$
Translations preserve this space and neither $y$ nor $x^2$ belongs separately. The three operators generate $I$: in the symbol quotient $Y=X^2$ and $X^3=XY=0$, leaving dimension at most three, and the original three polynomials give three independent dual functionals. With $A=A_1$ the first block is
$$
 C=\Phi\Phi_y-\Phi\Phi_{xx}+\Phi_x^2-i A\Phi^2 .
$$
The other two are $\Phi\Phi_{xy}-\Phi_x\Phi_y-i A_2\Phi^2$ and $\Phi\Phi_{yy}-\Phi_y^2-i A_3\Phi^2$. All carry charge two even at zeros.

Let $\rho=|\Phi|^2$ and $j_i=\operatorname{Im}(\bar\Phi\,\partial_i\Phi)$. Add the real interaction
$$
 L_{\rm b}=\rho j_y+2\rho_x j_x-\rho^2 A. \tag{6}
$$
Since $j_i$ gains $\rho\,\partial_i\alpha$, the finite change is exactly $\partial_x(\rho^2\alpha_x)$. With sources zero the same holds for each global shift since $DP=0$. On an initially constant unit field and $P=y+x^2/2$ the change is **one**. The density is genuinely non-strict. Direct expansion gives
$$
 L_{\rm b}=\operatorname{Im}(\bar\Phi^2 C)+\partial_x(\rho j_x).
$$
It has a bulk effect, for instance its source derivative is $-\rho^2$ and at fixed phase and sources its amplitude dependence is not generally a boundary term. It can be used together with the positive spatial squares from Section 2. For a lower energy bound on this contribution, complete the square in $C$ and include a sufficiently large positive multiple of $\rho^2$ in the potential.

## 6. Phase charts, genuine Wess–Zumino terms and source content

The use of the zero field in (5) matters. On a nonvanishing chart let $\Phi=R e^{i\theta}$ with $R>0$ and choose a real lift of $\theta$. A global shift now acts additively on $\theta$. For any formally self-adjoint constant-coefficient $H$ with $HP=0$ for every $P\in V$, the density $\theta H\theta/2$ varies by a divergence by Green's identity. The following tells when a given quasi-invariant local term can be gauged.

**Minimal-source criterion.** With just (1) and no extra fields, a completion up to divergences exists exactly when the ungauged density is equivalent to a strictly invariant one. Sufficiency follows from (3) with subtraction of $\ell$ on the phase jet. For necessity apply the finite local transformation $\alpha=-\theta$ to the completed density at zero sources. Modulo a divergence it becomes the completed density on
$$
 (R,0,-\partial_t\theta,-D_1\theta,\ldots,-D_m\theta),
$$
where $m$ now counts generators. This is strictly invariant under the global shifts. The substitution into a local divergence is legitimate as a differential identity. In particular all strict phase-jet dependence factors through linear annihilator readings, since the shift is translation along $W_s$. Equivalently one can test representability by these readings modulo divergences.

Here is a more explicit decision for a purely quadratic phase term, with translation-independent local couplings smooth near constant fields. In the polynomial ring of spacetime symbols let $J=(\partial_t,I)$ and denote reflection of a symbol by $q^*(\xi)=q(-\xi)$. Then the criterion for real self-adjoint $H$ is precisely
$$
 H\in J^*J . \tag{7}
$$
Indeed the second variation of a strict representative at constant amplitude and phase factors as a sum of products $D_i^* M_{ij} D_j$ with constant-coefficient polynomial entries, including the time row. The Hessian of a boundary term vanishes as an Euler operator. Conversely decompose $H$ in the product ideal and symmetrize by formal adjunction. Integration by parts gives the corresponding quadratic form in $D_i\theta$, which couples by replacing them with $D_i\theta-A_i$. This is an ideal membership test even for mixed generators. The star cannot in general be omitted.

For the group in Section 5 take $L=\theta_y^2/2$, so $H=-\partial_y^2$. Its global change for $P=a+bx+c(y+x^2/2)$ is $\partial_y(c\theta+c^2y/2)$. Yet (7) fails. On the spatial $Y$ axis (zero time and $X=0$), only the product $D^*D$ can supply the degree-two term $-Y^2$, forcing constant multiplier one. On the $X$ axis only $D^*D$ survives, giving an unavoidable $X^4$ coefficient one, in contradiction with $H$. Thus a prescription purporting to gauge every phase term by just those potentials would fail.

**A coupling with a second phase when needed.** Let $\chi$ shift by the same $\alpha$. For the example use
$$
 \tfrac12(\theta_y^2-\chi_y^2)+(\theta-\chi)A_3 .
$$
Its change is $\partial_y((\theta-\chi)\alpha_y)$. More generally take any quasi-invariant phase-chart density $L(R,\theta)$ and a fixed $R_0>0$. Subtract $L(R_0,\chi)$. Interpolate on the line from $(R_0,\chi)$ to $(R,\theta)$ in the real chart. As in (5), the difference equals, modulo a divergence, the integral of the Euler derivatives along the line contracted with $(R-R_0,\theta-\chi)$. Both factors are now strictly invariant for a common global shift: the linearization of an additive shift is the identity. Gauge the representative by subtracting the same lift from both phase jets. At zero sources and $\chi=0$ one recovers the original term up to a field-independent term and a divergence. This is an enlarged-field completion. It does not give a minimal-source completion in the obstructed case or imply dynamical stability of an added phase.

## 7. Comparison

[Gromov, Secs. III.A and III.H](https://arxiv.org/abs/1812.05104) poses the two construction problems. [Bidussi et al.](https://arxiv.org/abs/2111.03668) treat dipole theories and tensor couplings. [Wang, Chen and Ye, Eq. (4) and following](https://arxiv.org/abs/2412.10280) use the homogeneous cleared logarithm. [Hinterbichler and Joyce, footnote 4](https://arxiv.org/abs/2507.15932) discuss a logarithmic term in a different de Sitter setting. Polynomial-shift boundary terms have an extensive history, including [Hinterbichler and Joyce](https://arxiv.org/abs/1404.4047) and [Griffin et al.](https://arxiv.org/abs/1412.1046). [PC-1473, submission 3264](https://github.com/OpenRSI-Foundation/physics-commons/issues/3264) develops a curved-space polynomial connection with explicit dipole and quadrupole couplings. Our problem is flat and uses the derivative potentials (1). The general source lift, its use on the equivariant Euler representative at zeros, and the mixed boundary example and phase obstruction are the distinctions from just using a homogeneous logarithm or a connection on a polynomial multiplet.

See [the checks](check.py) for exact low-order identities. The arbitrary-order and all-density claims are proved above.
