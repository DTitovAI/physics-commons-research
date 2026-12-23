# A two-branch microscopic dielectric with a pole-preserving cavity Hamiltonian

**PC-14393.** We give a construction for a specified polarizable solid. It is a finite harmonic insulator in a closed, lossless cavity, with a charge form factor at each site. All spatial Maxwell harmonics enter. We obtain the entire low spectral subspace, its electric and magnetic profiles, and the interaction mediated by eliminated modes. There are ten mixed and three uncoupled electromagnetic modes below frequency 2, counting multiplicity. We also give finite positive Hamiltonian completions of the regular response with error of arbitrary even order in **squared** frequency. The results concern the stated microscopic model. They do not require an optical fit or purport to downfold arbitrary interacting electronic materials.

## 1. A finite sample and its bare parameters

Set the vacuum light speed, permittivity and mass unit to one. Ground the boundary of the perfectly conducting cube $(0,\pi)^3$. Place a $2\times2\times2$ crystallite at the tensor product of the sites $c_0=\pi/4,c_1=3\pi/4$ in each direction. Fix $h=\pi/4$ and put
$$
 f_i(r)=\sqrt{3/(2h)}(1-|r-c_i|/h)_+,\qquad
 F_j(\mathbf r)=\mathbf e_z \prod_{d=1}^3 f_{j_d}(r_d).
$$
The columns $F_j$ define an isometry $F$ from eight site amplitudes to square-integrable vector fields. Each site has two independent mass-normalized internal displacements $x_j,y_j$ along $z$, with polarization
$$
 P=F(x+2y)=Uu,\qquad u=(x,y).
$$
For example use two neutral pairs per site with opposite extended charge clouds of the displayed scalar shape. Use reduced mass one per pair, positive charge density equal to the shape for the first pair and twice it for the second, and opposite negative charges. Equivalently normalize each cloud to integral one and multiply its total charge by the integral of the original shape. Relative displacements to first order give $\rho=-\nabla\cdot P$, $\mathbf j=\dot P$, with the continuity equation identically. Take that linear constitutive law as the microscopic harmonic model. The finite form factors are physical model parameters.

Let $L_s$ be the graph Laplacian of the twelve nearest-neighbour bonds. The bare matter energy is $(|\dot u|^2+u^*Bu)/2$, with
$$
 B=\operatorname{diag}(3I/4+L_s/8,\ 15I+L_s/2).
$$
Only springs and site binding enter $B$. Neither macroscopic screening nor electromagnetic self-energy has been put into these constants. The sites have fixed centers and all sixteen relative coordinates are dynamical.

## 2. Cavity Hamiltonian and microscopic check

Write $L$ for orthogonal projection onto gradients of grounded potentials and $T=1-L$. On the transverse subspace use $A=\mathrm{curl}\,\mathrm{curl}$ with perfectly conducting electric boundary conditions. In the cube an orthonormal real component basis uses cosines in the component direction and sines in the other two directions. With all three indices positive the longitudinal unit vector in component coordinates is $(m,n,p)/\sqrt{\lambda}$ where $\lambda=m^2+n^2+p^2$. The two perpendicular directions have eigenvalue $\lambda$. With one zero index only the component along that index survives, and is transverse. This follows by differentiating the scalar sine products and using $\mathrm{curl}\,\mathrm{curl}=-\Delta$ on the divergence-free part. Completeness follows from the three product bases. No harmonic zero mode occurs.

Gauss' law gives $E_L=-LP$. In transverse vector potential coordinates $a$, the dipole Lagrangian contains
$$
 \tfrac12\|\dot a\|^2-\tfrac12\|A^{1/2}a\|^2
 -\langle TP,\dot a\rangle-\tfrac12\|LP\|^2
$$
besides the bare matter Lagrangian. This coupling is obtained from $\langle\dot P,a\rangle$ by a total derivative. The conjugate field momentum is $-D_T$. Rotate this canonical pair to $q=A^{-1/2}D_T$, $\pi_q=A^{1/2}a$. The result is
$$
 2H=|\pi_u|^2+\|\pi_q\|^2+
 u^*Bu+\|LUu\|^2+\|A^{1/2}q-TUu\|^2. \tag{1}
$$
The potential defines a positive operator $K$ by its closed quadratic form on $\mathbb R^{16}\oplus D(A^{1/2})$. Indeed $B\ge 3I/4$, $U$ is bounded and $\|A^{1/2}q\|\le\|A^{1/2}q-TUu\|+\|Uu\|$. This proves equivalence with the direct sum form, a positive gap and compact inverse by the cavity spectrum. Thus orthogonal expansion in mass coordinates diagonalizes (1). Quantum mechanically take one oscillator per normal coordinate and subtract the vacuum constant, equivalently second-quantize the positive frequency operator. Only finitely many oscillators occur below each finite frequency.

For time dependence $\exp(-i\omega t)$ set $s=\omega^2$. An eigenvector $(u,q)$ produces
$$
 E_L=-LUu,\qquad E_T=A^{1/2}q-TUu,\qquad
 \mathcal B=\mathrm{curl}\,E_T/(i\omega).
$$
Its equations are
$$
 (B-s)u=U^*E,\qquad (A-s)E_T=sTUu. \tag{2}
$$
These follow directly as well from the bound charges, oscillator force and Maxwell equations $\nabla\cdot(E+P)=0$, $\mathrm{curl}\,\mathrm{curl}\,E=s(E+P)$. The same amplitudes generate both field parts. Away from empty resonances the inverse mechanical susceptibility under a force on $u$ is
$$
 B-s+U^*LU-sU^*T(A-s)^{-1}TU. \tag{3}
$$
This field calculation with the microscopic nonlocal response agrees with (1), including its sign and its static limit. At bare poles use (1) directly. There is no second Coulomb kernel to add.

## 3. Resolving all low modes

Diagonalize the site reflections with vectors $e_\nu(j)=(-1)^{\nu\cdot j}/\sqrt8$ for three-bit $\nu$. The corresponding spring entries are $b=(3+|\nu|)/4$, $c=15+|\nu|$, with Hamming weight $|\nu|$. Define $G=Fe_\nu$. Its $z$ component has sine, sine, cosine indices $m,n,p$. The normalized overlap in one dimension at positive integer $k$ is
$$
 \sqrt{3/8}\,[d(k\pi/4)+(-1)^{\nu_i}d(3k\pi/4)]
 \operatorname{sinc}^2(k\pi/8), \qquad \operatorname{sinc}(z)=\sin(z)/z,
$$
with $d=\sin,\sin,\cos$ respectively. This is the Fourier integral of a triangular hat. The cosine zero mode has squared overlap $3/4$ for the sum and zero for the difference. The sine sum uses odd indices and the difference uses $2\bmod 4$. The cosine sum uses multiples of four and the difference uses odd indices. Different cell parities thus have disjoint triples even after either projection. Write $w_{mnp}$ for the product of the three squared overlaps, of total sum one by Parseval. Then
$$
 \ell=\|LG\|^2=\sum w_{mnp}p^2/\lambda,\quad
 t_\lambda=\Pi_\lambda TG,\quad
 \|t_\lambda\|^2=\sum_{m^2+n^2+p^2=\lambda}w_{mnp}(m^2+n^2)/\lambda
$$
with $\Pi_\lambda$ the transverse cavity projection. Each nonzero $t_\lambda$ uses one direction, even for repeated eigenvalues. The others orthogonal to every such direction are free photons.

In one parity put $v=(1,2)^t$. For its amplitudes $X,Y$ the inverse response is
$$
 M(s)=\operatorname{diag}(b-s,c-s)+g(s)vv^t,\quad
 g(s)=1-\sum_{\lambda}\frac{\lambda\|t_\lambda\|^2}{\lambda-s}
 =\ell-s\sum_\lambda\frac{\|t_\lambda\|^2}{\lambda-s}. \tag{4}
$$
Only nonzero $t_\lambda$ enter. On each gap $M'(s)\preceq-I$. Its determinant is
$$
 D(s)=(b-s)(c-s)+[c-s+4(b-s)]g(s).
$$
At $s=0$, $M$ is positive definite. At 4 the certified determinant in every parity is negative (see below). Only 000 and 001 have a bright empty resonance in this interval, respectively 2 and 3. In both cases $b<\lambda<c$ and $4(b-\lambda)+c-\lambda>0$ there. Thus just below the resonance one eigenvalue diverges negatively and the other is positive, by compression to $v^\perp$. Just above it the matrix is positive definite. There is no coupled root at the resonance itself. The resonant field equation first forces $X+2Y=0$, then testing the matter equation on $v^\perp$ forces both amplitudes to vanish, and the coupling to the resonant direction forces its amplitude to vanish as well. Strict monotonicity now gives two simple bright roots in each of those parities and one each in the other six. The empty eigenvalues below 4 have multiplicities three at 2 and two at 3. Removing one direction at each leaves three dark modes. This also explains why inspecting mechanical poles alone would give an incomplete Hamiltonian.

For clarity, the endpoint signs can be checked without computation. In parity 000 the prefactor at 4 is $-2$, and all higher bright triples have $\lambda\ge 10$, hence $g(4)\ge-4/6$. In all other parities that prefactor is nonnegative and at most 4. For 001 it is zero. For the rest all coupled $\lambda>4$, so $g(4)\le1$. Since $(4-b)(c-4)\ge(5/2)11$, these bounds suffice.

At each bright root $s_j$ take the kernel of $M$ and normalize $X+2Y=1$. Indeed otherwise a nonzero vector would require $b=c$. Then
$$
 X=\frac{c-s_j}{c-s_j+4(b-s_j)},\qquad Y=(1-X)/2,\qquad
 q_\lambda=\frac{\sqrt{\lambda}}{\lambda-s_j}t_\lambda,\qquad
 Z_j=X^2+Y^2+\sum_\lambda\frac{\lambda\|t_\lambda\|^2}{(\lambda-s_j)^2}.
$$
The denominator in $X$ cannot vanish at such a root by the determinant formula. Divide the entire vector by $\sqrt{Z_j}$ to obtain $w_j^{\rm mode}$. In particular
$$
 E_{Lj}=-LG/\sqrt{Z_j},\qquad
 E_{Tj}=\frac{1}{\sqrt{Z_j}}\sum_\lambda\frac{s_j}{\lambda-s_j}t_\lambda. \tag{5}
$$
In 001 all three index distributions are identical on the odd integers, so $\ell=1/3$ by permutation. Both 3 and 11, and infinitely many other transverse harmonics, have nonzero weight. This is a genuine profile change, with distinct relative harmonic factors at the two roots, and nonzero longitudinal electric field in both. Equations (2) and (5) also determine the magnetic field. For a dark vector take $u=0$ and any orthonormal transverse $q$ in the unused directions.

## 4. The reduced Hamiltonian and the screening ledger

Let $J$ inject generalized forces on the sixteen displacements, and $h_j=J^*w_j^{\rm mode}$ including the dark modes with $h_j=0$. Let $P_<$ be the entire spectral projection of $K$ below 4 and $P_>=I-P_<$. For constant source $f$ the desired finite Hamiltonian is
$$
 H_{<}(f)=\tfrac12\sum_{s_j<4}(\Pi_j^2+s_j Q_j^2)
 -\sum_{s_j<4} f^t h_j Q_j-\tfrac12 f^t C f,\quad
 C=(B+U^*LU)^{-1}-\sum_{s_j<4} h_jh_j^t/s_j. \tag{6}
$$
The canonical transformation is the expansion of both positions and momenta in the same mass-orthonormal modes. Equation (5) gives the field per unit coordinate. At zero source the restriction to the retained subspace is exact, including all excitations below frequency 2 above the vacuum in these units. For static sources minimize the other squares, or translate the high oscillators in the quantum Hamiltonian. The eliminated energy is exactly the last term of (6), up to a constant independent of $f$. In particular $C=J^*P_>K^{-1}P_>J\succeq0$. If $f$ is linear in external static occupations the last term is their induced interaction. For dynamical response it is an instantaneous approximation to the high sector.

This gives two distinct and compatible representations.

* Before spectral reduction, eliminating only the transverse field gives (4). Eliminating $Y$ as well gives $b-s+g(s)(c-s)/(c-s+4g(s))$ for the inverse $X$ response wherever the denominator is nonzero. The $4g$ term comes from the second pair, including its coupling back through the common field. Retaining $Y$ explicitly **and** making that replacement in $g$ repeats its polarization.
* In (6) each low polariton already contains both pairs and the field. The interaction parameter $C$ includes only the complement. The low poles produce the rest of the screening when the $Q_j$ respond. The measured total dielectric function is never supplied as a background. Static minimization of $q$ in (1) sets $D_T=TP$, leaving precisely $B+U^*LU$ and verifying the first term of $C$ without any mode sum.

For complex $|s|<4$ subtract the common low principal parts at poles by analytic continuation. Write $R(s)=J^*(K-s)^{-1}J$. Then
$$
 R(s)-\sum_{s_j<4}\frac{h_jh_j^t}{s_j-s}-C
 = V^*[(I-sD)^{-1}-I]V,\quad
 V=K^{-1/2}P_>J,\quad D=K^{-1}|_{\rm high}.
$$
The norm is bounded by $\|C\||s|/(4-|s|)$ since $\|D\|\le1/4$. This is an error on the response itself after matching all poles and weights. For a real $0\le s<4$ it is positive semidefinite. Positions and weights of the poles have no truncation error in the analytic construction. Numerical evaluation of the infinite sums needs enclosures.

### Optional dynamical improvement without duplicated poles

Use the span of $V,DV,\ldots,D^{k-1}V$ (all columns), take any isometry $S$ onto it, and form $D_k=S^*DS$, $V_k=S^*V$. On that finite span $0<D_k\le I/4$. Replace the last term of (6) by at most $16k$ canonical oscillators of stiffness $D_k^{-1}$ with source coupling $-z^tD_k^{-1/2}V_k f$. Empty spans can be dropped. They give $V_k^*(I-sD_k)^{-1}V_k$ and no poles below 4. For $0\le i\le k-1$, $S D_k^i V_k=D^iV$ by induction. Taking inner products matches moments through $2k-2$. Inserting one $D$ between the two highest powers also matches $2k-1$. Thus the error on the common regular part is at most
$$
 2\|C\| (|s|/4)^{2k}/(1-|s|/4).
$$
The construction uses only moment Gram matrices, obtainable by expanding (3) at zero and subtracting the low terms. For $k=1$ the mass and first moment already determine the auxiliary oscillator matrix on the range. A second copy of $C$ would spoil the static identity. This is a direct use of moment compression, with no claim of a new general approximation method.

## 5. Reproducible enclosures and falsifiers

The companion [integer and rational calculation](check.py) uses $N=39$ on each axis and includes the omitted mass. The nonzero positive-index Fourier weights use $\sin^2(k\pi/8)$, enclosed by integer square roots, with $\pi$ enclosed by alternating series in Machin's identity. All divisions of the scaled bounds round outward. If the retained mass is at least $1-R_N$, the missing terms subtracted from one in (4) lie between zero and $R_N L_N/(L_N-s)$ for $0\le s\le4$, $L_N=(N+1)^2$. For $-g'$ the corresponding upper bound is $R_N L_N/(L_N-s)^2$. These follow from monotonicity in $\lambda$ on the omitted range. The bounds vanish with $N$ by Parseval as arithmetic precision is increased. The script checks opposite strict determinant signs in each stated enclosure. Root counts use the analytic argument in Section 3. See [all intervals](checks.txt).

In parity 001 an $X$ force has static response
$$
 \chi_X(0)=[1+(1/3)16/(16+4/3)]^{-1}=13/17 .
$$
The two bright squared frequencies lie in $[1.1561,1.1563]$ and $[3.1086,3.1088]$. Their positive weights $X^2/Z_j$ lie in $[0.8309,0.8312]$ and $[0.1355,0.1357]$. The omitted static response $C_{XX}$ is strictly between $0.0022$ and $0.0024$, using the tighter machine enclosures. Thus even the correct two poles in this sector do not by themselves reproduce the static response. Deleting the transverse polarization square changes $g(0)$ from $1/3$ to $-1/3$. Pre-screening the longitudinal kernel by the same $Y$ while retaining it changes the starting value to $4/13$. Both fail the $13/17$ test.

## 6. Scope and relationship to earlier work

[PC-14393](https://openrsi.foundation/openrsi-physics/commons/p/PC-014393/) allows one specified polarizable solid. The common-challenges discussion in [Fluctuation engineering in cavity quantum materials](https://arxiv.org/abs/2604.08666) motivates profile reconstruction and screening bookkeeping. [Cavity Control of Strongly Correlated Electrons Beyond Resonant Coupling](https://arxiv.org/abs/2603.18933) discusses the need to respect a preexisting reference dressing. Here all electrodynamics is explicit and the reference contains only springs and binding. [Udina, Hagenmüller and Paul](https://arxiv.org/abs/2610.18999) discuss electronic screening of phonon polaritons. [Gubbin and De Liberato](https://arxiv.org/abs/2201.10948) already treat longitudinal-transverse polaritons and field reconstruction. Mode diagonalization and the presence of both components are established ideas.

[Qian, issue 3078](https://github.com/OpenRSI-Foundation/physics-commons/issues/3078) gives a constrained harmonic profile, two transverse components and a static Schur elimination with an inverse-operator error bound. We use the same displacement-square physics. Here all cell coordinates are free, all cavity modes contribute, the finite reduced model retains the true low poles and weights, and the omitted screening is isolated with a regular-response estimate. The numerical values of that other model are not benchmarks for this different solid. No claim concerns dissipation, bulk extrapolation, ab initio accuracy, or a nonlinear correlated material.
