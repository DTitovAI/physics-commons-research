# A negative canonical gap with an exact scalar Kohn–Sham ensemble

Denis Titov (Independent researcher)

## 1. Statement and precise scope

Consider the question [PC-7041](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7041) about $G=E(2)+E(4)-2E(3)$ and the frontier gap $g$. Use atomic units, three-dimensional space, electron spin $1/2$, fixed nuclei, and the absolute ground energy on the antisymmetric space. Nucleus-nucleus repulsion may be included or dropped consistently. For Kohn–Sham (KS) use a common real multiplicative potential and a fixed-number ground ensemble. We specify the semibounded Schrödinger form explicitly. The potential is finite almost everywhere. We allow singular potentials and the closed form obtained by completing the natural integral form, with no boundary condition on a surface and no nonlocal operator in the Hamiltonian.

**Counterexample.** For nine unit positive charges at the sites of [Jiang and Liu, Eq. (1.4)](https://hexagonmath.org/2612.01926v1), dilated by a sufficiently large finite factor, take a pure three-electron ground state. It is bound, and its spin-summed density has an exact KS representation in the above sense. We have

$$
G<0,\qquad g=0.
$$

The new step proposed here is the KS representation. The bound negative second difference in this geometry is due to Jiang and Liu. [geometry.md](geometry.md) gives a shorter large-distance verification, including the discrete certificate, and an alternative route starting from the unbound example of Di Marino, Lewin and Nenna. Either route suffices. The rest of this paper proves the following statement independently of the choice of nuclei.

**Three-electron lemma.** The density of an absolute pure ground state of a three-electron molecule with finitely many Coulomb nuclei admits the above scalar representation. There is a simple spatial lowest eigenvalue and a spatial eigenvalue at the bottom of its orthogonal complement. With spin the latter shell is partly occupied.

The claim concerns exactly the canonical comparison in the question. The integer 3 here lies strictly above the chord from 2 to 4. Adjacent canonical sectors therefore do **not** give the slopes of the lower ensemble envelope at 3. This example cannot be used to infer a negative exchange-correlation potential jump under that extra hypothesis. We also impose no $L^{3/2}+L^\infty$ restriction on the KS potential. Section 7 distinguishes that version of the problem.

## 2. The density and its positivity set

Let $\Psi$ be such a pure state, $n(x)=3\|\Psi(x,\cdot)\|^2$, summing over spins including the first, and $w=\sqrt n$. Then $\int n=3$. The Coulomb Hamiltonian has operator domain $H^2$ by the Hardy inequality and relative boundedness with bound zero. The Hilbert-space norm chain rule gives $w\in H^1$. Differentiating the squared norm gives $\Delta n\in L^1$ by Cauchy–Schwarz, using second derivatives on one factor and two first derivatives in the other term. This calculation holds distributionally by smooth approximation.

Off the finite nuclear set $Z$, $n$ is real analytic by [Fournais et al.](https://arxiv.org/abs/math-ph/0211075) (sum the finitely many spin components). Thus $\Omega=\{x\notin Z:n(x)>0\}$ has full measure. It is connected. To see this, suppose $U$ is one component with a second component present. Multiply $\Psi$ by the indicator of $U^3$. This produces an antisymmetric $H^1$ function with gradient given by the restricted gradient. Here are details. In each variable replace the indicator by $\mathbf1_U\chi(w/\epsilon)$ with $\chi$ smooth between 0 and 1, zero through 1 and one above 2. Away from $Z$ this multiplier vanishes near the boundary of $U$. The squared norm of each extra derivative term is bounded by

$$
C\epsilon^{-2}\int_{\epsilon<w<2\epsilon} n|\nabla w|^2
\le 4C\int_{0<w<2\epsilon}|\nabla w|^2\longrightarrow0.
$$

The finitely many nuclear planes $x_i=R_a$ have locally zero $H^1$ capacity in configuration space by ordinary radial cutoffs in three transverse dimensions. Equivalently the distributional gradient identity extends across them by testing against cutoffs and applying Cauchy–Schwarz with the vanishing cutoff gradient norm. The remaining terms converge by dominated convergence.

Both pieces in this split are nonzero since off the collisions and nuclei a nonzero spin component of $\Psi$ is analytic on a connected open set and cannot vanish on any open box there (analytic elliptic regularity). Norm and energy split additively. Both pieces would attain the ground energy and hence be eigenfunctions. The same analyticity contradicts the open set on which the restricted piece vanishes. The eigen-equation holds in the full space because the antisymmetric subspace reduces the Hamiltonian.

We use also that $\Omega^c$ has zero local $H^1$ capacity. A proof from the preceding connectivity and analyticity is in [domain.md](domain.md). In particular no codimension-one Dirichlet wall is inserted.

## 3. An occupation constraint as a single scalar multiplier

On the **spatial** space minimize $T(\gamma)=\operatorname{Tr}(-\Delta\gamma)$ at fixed density $n$ over real positive trace-class operators with $\|\gamma\|\le s$. Here $T$ is twice the usual kinetic energy, defined by the positive form. The fixed diagonal means $\operatorname{Tr}(M_b\gamma)=\int b\,n$ for bounded multipliers $M_b$. The trace is 3. Write $K(s)$ for this minimum, $s\ge1$. We need only real orbitals in the minimization. The eventual operator inequality extends to complex tests by splitting real and imaginary parts.

The feasible set at $s=1$ is nonempty. Put $m(t)=\int n(t,y)\,dy$ and $F(t)=\frac13\int_{-\infty}^t m$. The function $\sqrt m$ belongs to $H^1(\mathbb R)$ by the norm chain rule and is bounded. Multiply $w/\sqrt3$ in turn by $1,\sqrt2\cos(2\pi F),\sqrt2\sin(2\pi F)$. The three functions are $H^1$, orthonormal by the uniform cumulative variable, and their squared sum is $n$. Use the projection they span.

For attainment, choose a nonnegative locally bounded weight tending to infinity sufficiently slowly that $\int Wn<\infty$ (increase by steps along summable mass tails). The form of $1-\Delta+W$ has compact embedding by Rellich compactness on balls and tightness. Uniform energy bounds therefore make the trace outside a growing finite-rank spectral projection tend uniformly to zero. The off-diagonal blocks tend to zero in trace norm by factoring through $\sqrt\gamma$ and using Hilbert–Schmidt Cauchy–Schwarz. Trace-norm convergence preserves the density against bounded multipliers, reality, positivity and the norm bound. Kinetic energy is lower semicontinuous by positive spectral truncation.

In a real eigenbasis absorb the square roots of positive occupations into the orbitals $f_j$. Put $u_j=f_j/w$ on $\Omega$. We have
$$
\gamma=\sum_j |f_j\rangle\langle f_j|,\quad
\sum_j u_j^2=1,\quad \int n u_i u_j=p_i\delta_{ij},\quad
T=\int|\nabla w|^2+\int n A,\quad A=\sum_j|\nabla u_j|^2. \tag{1}
$$
Indeed $(f_j)$ is an $\ell^2$-valued Sobolev field. On compact subsets of $\Omega$ divide by the smooth positive $w$ and differentiate its squared unit length to cancel the cross term. Integrate over the full-measure set. Thus $K(3)=\int|\nabla w|^2$ by using a single orbital $w$, and $K(2)>K(3)$ since equality would force a constant direction on connected $\Omega$, giving norm 3.

$K$ is finite, convex by mixing, and nonincreasing. At 2 any supporting slope $-\lambda$ satisfies $-\lambda\le K(3)-K(2)<0$. A minimizer at 2 must have norm 2 by this same supporting inequality. It minimizes
$$
T(\gamma)+\lambda\|\gamma\| \tag{2}
$$
among all density-preserving competitors of norm at least 1, which suffices locally. Since $2+2>3$, the top eigenvalue 2 is simple and isolated. Denote the corresponding weighted orbital by $f_0=wu_0$, with normalized eigenvector $f_0/\sqrt2$.

## 4. A comparison valid for every test orbital

For a real bounded $b\in H^1_{\rm loc}(\Omega)$ with $\int n|\nabla b|^2<\infty$ use the positive variation
$$
\gamma_t=M_{\sqrt{1-tb^2}}\,\gamma\,M_{\sqrt{1-tb^2}}
          +t |wb\rangle\langle wb|,\qquad t\downarrow0.
$$
Here $M$ denotes spatial multiplication. The density is unchanged and the norm stays near 2. Finite energy follows by the product rule on $\Omega$, followed by removability of the polar set for functions with square-integrable value and gradient (see [domain.md](domain.md)). All $u_j$ and $|u_0|$ are allowed tests.

The new unit vector field is $(\sqrt{1-tb^2}\,u,\sqrt t\, b)$. Its squared gradient is $(1-tb^2)A+t|\nabla b|^2/(1-tb^2)$ by orthogonality. For the norm derivative, the first variation of the operator is
$$
-\tfrac12(M_{b^2}\gamma+\gamma M_{b^2})+|wb\rangle\langle wb|.
$$
Take its expectation in $f_0/\sqrt2$ by simple eigenvalue perturbation (operator-norm remainder $O(t^2)$ and a gap of at least 1 to all other eigenvalues). In detail, with $e=f_0/\sqrt2$ the first part contributes $-2\langle e,M_{b^2}e\rangle$ and the added orbital contributes $|\langle e,wb\rangle|^2$. The result is $-\int n b^2u_0^2+\tfrac12(\int n b u_0)^2$. Therefore (2) implies
$$
Q(b)=\int n\big(|\nabla b|^2-(A+\lambda u_0^2)b^2\big)
 \ \ge\ -\tfrac{\lambda}{2}\left(\int n b u_0\right)^2 . \tag{3}
$$
The rightmost term appears only in the comparison. It will not be a term of the potential.

For $b=u_j$ the sum of the left sides is $-2\lambda$ by (1), and the right sides sum to the same number by orthogonality. The gradient and potential sums are separately integrable. Thus every occupied orbital saturates (3). Polarizing the nonnegative difference yields
$$
Q(u_j,b)=-\lambda\,\mathbf1_{j=0}\int n u_0 b . \tag{4}
$$
Moreover $Q(|u_0|)=Q(u_0)=-2\lambda$. Applying (3) to $|u_0|$ forces $|\int n |u_0|u_0|=2$, hence $u_0$ has a fixed sign. Choose it nonnegative.

## 5. A local potential and its closed form

Set on $\Omega$
$$
2v=\frac{\Delta w}{w}-A-\lambda u_0^2,\qquad h=-\tfrac12\Delta+v. \tag{5}
$$
Assign values arbitrarily on the null complement. This is a real measurable function, locally integrable and locally bounded **above** on $\Omega$. On compact subsets there the first term is smooth. Also
$$
\int n|2v|\le \tfrac12\int|\Delta n|+\int|\nabla w|^2+\int n A+2\lambda<\infty, \tag{6}
$$
since $w\Delta w=\Delta n/2-|\nabla w|^2$ on $\Omega$.

For $\phi\in C_c^\infty(\Omega)$ use $b=\phi/w$. Integration by parts gives
$$
q(\phi):=\int(|\nabla\phi|^2+2v|\phi|^2)=Q(\phi/w)
  \ge -\lambda|\langle f_0/\sqrt2,\phi\rangle|^2. \tag{7}
$$
The polarized identity with one compactly supported factor applied to (4) gives
$(-\Delta+2v)f_0=-\lambda f_0$ and $(-\Delta+2v)f_j=0$ for $j>0$ weakly on $\Omega$. In particular $f_0$ is locally bounded there by $w$. It is locally bounded away from zero in the essential sense. On any relatively compact ball choose $C\ge0$ bounding $2v+\lambda$ from above. Then $(-\Delta+C)f_0\ge0$ weakly. The weak Harnack inequality on smaller balls bounds the essential infimum below by a positive multiple of a local positive-power mean. Nonvanishing propagates from one ball along overlapping balls by connectedness.

Here is a closability check particularly relevant to singular potentials. On $C_c^\infty(\Omega)$,
$$
q(\phi)+\lambda\|\phi\|^2=\int f_0^2|\nabla(\phi/f_0)|^2 . \tag{8}
$$
Use $|\phi|^2/f_0$ in the ground equation. It is bounded, compactly supported and $H^1$, and bounded smooth mollification converging almost everywhere along a subsequence justifies it since $v f_0$ is locally integrable. The right side is closable. Indeed if $\phi_m\to0$ in $L^2$ and the weighted quotient gradients are Cauchy, then on every compact subball $\phi_m/f_0\to0$ in $L^2$ and its gradients converge in $L^2$ by the local two-sided bounds. Their limit is zero distributionally. Hence the global weighted limit is zero.

Use the closure of $q/2$ for $h$. This is also precisely the closure of the natural integral form on $H^1(\mathbb R^3)\cap L^2(|v|\,dx)$. The density argument is in [domain.md](domain.md). All occupied $f_j$ belong to this latter domain by (6) and $|f_j|\le w$. Thus the weak equations on the core extend by form continuity. Every $f_j$ belongs to the operator domain with the stated eigenvalue for $2h$. This avoids assuming that an equation holding only away from the zeros automatically gives a global eigenfunction.

## 6. Filling and ordering

Inequality (7) passes to the closed form. The bottom of $h$ is $-\lambda/2$ with simple normalized spatial eigenfunction $f_0/\sqrt2$. Its orthogonal complement has nonnegative energy and contains the nonempty orthogonal family $f_j/\sqrt{p_j}$, $j>0$, at zero energy. This is a global ordering argument including any continuum or other unoccupied levels.

Doubly occupy the lowest spatial orbital with opposite spins. For the third spin orbital choose $f_j/\sqrt{p_j}$ with probability $p_j$ for $j>0$, and either spin with equal probability. These weights sum to 1 and the mixture of Slater determinants is trace class. Each determinant attains the three-electron ground energy since only two spin orbitals can occupy the negative level. Its ensemble density is $|f_0|^2+\sum_{j>0}|f_j|^2=n$. An occupied and an available spin orbital both lie at the frontier 0, so $g=0$. Even under a convention using the next distinct unoccupied edge, the edge is nonnegative, which suffices for $G<g$.

## 7. Comparison and limits

The empirical sign discussion around Eq. (71) of [Carrascal et al.](https://arxiv.org/abs/1502.02194) motivates the comparison. The convexity arguments in [Burgess, Linscott and O'Regan](https://arxiv.org/abs/2309.17443) require their stated functional hypotheses. Here the input is the canonical sequence, even at an integer skipped by grand-canonical minimization.

The [OpenAI preprint on failure of KS ensemble representation](https://github.com/openai/math/blob/main/preprints/A-Coulomb-Ground-State-Density-without-Kohn-Sham-Ensemble-Representation-September-25-2026/build/main.tex) concerns potentials in $L^{3/2}+L^\infty$. Its use of a density factor and an orbital direction is relevant to (1). We use a variable occupation cap and one extra test orbital to get (3) without any a priori finite rank or a regular dual potential. No implication of membership in that smaller space, decay to a constant at infinity, or form boundedness of the negative part with relative bound below one is asserted. If any such condition is added to the problem, the proof does not settle that variant. The precise domain intended by the semibounded-form wording deserves independent scrutiny.
