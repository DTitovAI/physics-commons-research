# A disordered metal test from a local Hamiltonian

Supplement to the [partial result on PC-2503](proof.md), responding to the [request for a microscopic test](https://github.com/OpenRSI-Foundation/physics-commons/issues/848#issuecomment-7695080862).

## A. Statement and physical scope

Use units $\hbar=k_B=1$ and lattice spacing one, with $b=1/T$. Restore time in physical units by $b=\hbar/(k_B T)$ and velocities by the lattice spacing divided by the time unit. We consider the **charge** channel. On a periodic chain of even length $L$ put a column $c_x$ of $M$ fermionic orbitals at each site. At half filling (chemical potential zero in the limiting particle-hole symmetric model) use
$$
\mathcal H=-t\sum_x(c_x^\dagger c_{x+1}+c_{x+1}^\dagger c_x)
+W\sum_x c_x^\dagger X_x c_x,\qquad t,W>0.
$$
Here $X_x$ are independent static complex Hermitian Gaussian matrices of covariance
$\mathbb E X_{x,ij}X_{y,kl}=M^{-1}\delta_{xy}\delta_{il}\delta_{jk}$. This is the **block Anderson** variant in [Peled et al., (1.2)](https://arxiv.org/pdf/1608.02922#page=2), up to the additive diagonal kinetic shift and the choice of units. The hopping is deterministic. All one-particle traces are per site and orbital. Take the average of the connected thermal correlations over the quenched disorder, with $M\to\infty$ at fixed $L$, then $L\to\infty$, **before** taking the DC, low-temperature or long-wavelength limits. This is a quadratic local many-fermion model with a controlled large-orbital limit. It has elastic scattering only.

Let $C_b$ be the thermal variance of total charge per site and orbital. Use the equilibrium speed
$$
V_b^2=\frac{\langle J(-ib/2)J(0)\rangle_c}{LM C_b}
$$
with the averages and limits just specified. $J$ is the total charge current with particle charge one. This is $V^2$ in the main proof. It requires one midpoint covariance and a susceptibility. It involves **no** time defined from the DC response and **no** infimum over moments. Write $D_b$ for the Green–Kubo integral with the same susceptibility normalization as (2) in the main proof, i.e. the conductivity divided by the charge susceptibility in these units.

**Theorem A.** At every $b>0$ in this model,
$$
 D_b\ \ge\ \frac b\pi V_b^2>0.
\tag{A1}
$$
The coefficient $1/\pi$ is optimal uniformly in temperature. Put
$$
 \Gamma\sqrt{4t^2+\Gamma^2}=W^2,\qquad \Gamma>0 .
$$
For fixed $t,W$ as $b\to\infty$,
$$
 bV_b^2\longrightarrow\frac{2\pi t^2}{\Gamma},\qquad
 D_b\longrightarrow\frac{2t^2}{\Gamma}.
\tag{A2}
$$
For the **original** definitions (3), [the second supplement, §5](cuts.md) proves at all $b>0$ that
$$
 \ell_b\ge 3/(4 e a_1),\qquad
 v_b^2\ge V_b^2/(1+4 e b a_1/3).
$$
The first commutator determines $a_1$. Furthermore, as $b\to\infty$ it proves that
$$
 \frac{\ell_b}{b}\longrightarrow\frac1\pi,\qquad
 b v_b^2\longrightarrow\frac{2\pi t^2}{(1+\pi)\Gamma}.
\tag{A3}
$$
In particular, these are lower as well as upper estimates. No value of $D_b$ is used to derive the limits of $V_b$ or $\ell_b$. The thermal and charge extensions to several orbital groups are in [channels.md](channels.md). The physical application is the elastic-scattering test of [Hartnoll and Mackenzie, pp. 67–68](https://arxiv.org/pdf/2107.07802#page=67). At weak fixed disorder $\Gamma\sim W^2/(2t)$ as $W/t\to0$. The clean Fermi speed is $2t$. The band-centre elastic width $\Gamma$ gives the scattering time scale $\tau=1/(2\Gamma)$. By lowering temperature at fixed disorder one has $\tau/b\to0$ and both speeds are small compared with $2t$. For instance $V_b^2/(2t)^2\sim\pi\tau/b$.

The large-orbital resolvents and the presence of diffusion in this class are established background. See [Neu and Speicher, Theorems 2–3 and §3, in particular (3.47)–(3.57)](https://arxiv.org/pdf/cond-mat/9410064) on the free-disorder limit. The midpoint conductivity approximation is also established, e.g. [Chakraborty, Denteneer and Scalettar, (4)–(5)](https://arxiv.org/pdf/cond-mat/0609717#page=2). The claims here concern the **direction and sharp constant of an inequality** valid at all temperatures in this model and the evaluation of the equilibrium cut infimum. We derive the formulas needed for these claims below.

## B. The limiting two-energy current law

Let $H$ be the one-particle operator. Write $\epsilon(p)=-2t\cos p$, $j(p)=2t\sin p$ for dispersion and current. Momentum integrals below are against $dp/(2\pi)$ on a period. Use the resolvent convention $(z-H)^{-1}$. The limiting diagonal-in-momentum mean resolvent is
$$
 G_p(z)=\frac{1}{\zeta(z)-\epsilon(p)},\quad
 \zeta(z)=z-W^2 m(z),\quad
 m(z)=\int G_p(z)\,\frac{dp}{2\pi}
      =\frac1{\sqrt{\zeta(z)^2-4t^2}} .
\tag{B1}
$$
The square root is asymptotic to $\zeta$ at infinity. The Stieltjes transform here has **negative** imaginary part in the upper half-plane. The double transform of the current measure is
$$
 \lim \frac{1}{LM}\mathbb E\operatorname{Tr}
 [j(z-H)^{-1}j(w-H)^{-1}]
 =\int j(p)^2G_p(z)G_p(w)\,\frac{dp}{2\pi}.
\tag{B2}
$$

Here are details of the large-$M$ evaluation. For a fixed polynomial at finite $L$, expand in onsite insertions separated by deterministic spatial matrices tensored with the orbital identity. The normalized orbital trace of a word with $2k$ Gaussian insertions is a Wick sum. Each pairing $\sigma$ identifies the paired sites and contributes the orbital factor
$M^{\#\operatorname{cycles}((1\,2\ldots 2k)\sigma)-k-1}$. Indeed the covariance reverses the two orbital indices, leaving one free sum per cycle. The exponent is zero exactly for noncrossing pairings and otherwise negative. One way to see this is to multiply the cycle by the disjoint transpositions one at a time. A transposition splits a cycle or joins two. Noncrossing chords can all split by peeling the two subintervals of the first chord. A crossing pair can be chosen first and second, forcing a join. Odd words vanish.

Thus contractions of the leading terms are nested, with covariance map
$S(B)_{xy}=W^2\delta_{xy} B_{xx}$ on spatial matrices. Summing first returns gives $G=(z-H_0-S(G))^{-1}$, where $H_0$ is the clean hopping operator. More explicitly, at the first insertion one either takes a deterministic step or pairs the Gaussian step with a return, enclosing another resolvent series. The equation is $zG=I+H_0G+S(G)G$. For the chain of two resolvents separated by a deterministic insertion $B$, the corresponding sum $U$ satisfies
$$
 U=G(z)B G(w)+G(z)S(U)G(w).
\tag{B3}
$$
Indeed either no pair spans $B$, or the outermost spanning pair encloses the two-resolvent word with $B$ and has one independent one-resolvent word on each outside side. For $B=j$, the diagonal of $G(z)jG(w)$ vanishes by parity, so the first term alone solves (B3) as a formal series. Taking the trace against $j$ gives (B2). This cancellation would require justification anew with a different vertex.

These expansions give identities of limiting measures. For clarity, all one-energy measures are positive, including those at a fixed clean momentum averaged over orbitals. The two-energy measure assigns to a rectangle the normalized trace of $j\,\mathbf1_A(H)j\,\mathbf1_B(H)$, a squared Hilbert–Schmidt norm. Its marginals are bounded by $4t^2$ times the density-of-states measure. At each fixed order the traces converge by the preceding finite word calculation. The limiting single-resolvent moments of order $n$ are bounded in absolute value by $(2t+2W)^n$ via the operator norm of the hopping, the norm $W^2$ of $S$ and the Catalan bound $4^k$ for $2k$ Gaussian insertions. This also holds for every clean momentum in the limit. Higher even moments give tightness and passage of each fixed moment, and the resulting compact support gives uniqueness. Thus the series at infinity describe the actual limiting transforms. Taking $L\to\infty$ gives the momentum integral by Riemann sums at each order. Analytic continuation gives (B1)–(B2) off the real axis. The arcsine integral in (B1) follows by the unit-circle substitution.

Write $A_p(E)=-\pi^{-1}\operatorname{Im}G_p(E+i0)$, $\rho(E)=\int A_p(E)\,dp/(2\pi)$. These densities exist with no omitted atoms in the momentum average. Indeed for $z=E+i\eta$,
$$
 \int |G_p(z)|^2\,\frac{dp}{2\pi}
 =\frac{-\operatorname{Im}m(z)}{\eta-W^2\operatorname{Im}m(z)}
 \le W^{-2}.
\tag{B4}
$$
The Poisson regularizations of the joint momentum–energy law are bounded in $L^2$ on compact energy intervals, so their weak measure limit has a density there. Its boundary formula follows by Poisson convergence, or directly from §C. The two-energy current density therefore factors as
$$
 K(E,E')=\int j(p)^2 A_p(E)A_p(E')\,\frac{dp}{2\pi}.
\tag{B5}
$$
This follows by uniqueness in (B2), and $0\le K\le4t^2/(\pi^2 W^2)$ by (B4). In particular there is no hidden singular current component at zero frequency.

## C. Why the diagonal kernel is largest at half filling

This step uses the cosine dispersion. Inside the band set
$$
 \zeta=2t\cosh(r+i\theta),\qquad
 1/m=2t\sinh(r+i\theta),\qquad r>0,\quad0<\theta<\pi .
$$
Separating real and imaginary parts of $E=\zeta+W^2m$ yields
$$
 W^2=4t^2\tanh r\,(\sinh^2 r+\sin^2\theta),\qquad
 E=2t\,\frac{\cosh(2r)}{\cosh r}\cos\theta .
\tag{C1}
$$
For each angle the first right side increases strictly from zero to infinity in $r$. Thus $r$ increases with $|\cos\theta|$ and $E$ increases strictly with $\cos\theta$. The image is a single symmetric band.

For a boundary justification, (B4) bounds $m$ by $1/W$. Each subsequential boundary value with $\operatorname{Im}\zeta>0$ satisfies (C1), hence is unique. If $\operatorname{Im}\zeta\to0$, the real limiting $\zeta$ must lie outside $[-2t,2t]$ by (B4) and Fatou. On the positive exterior write $\zeta=2t\cosh r$, so $E=2t\cosh r+W^2/(2t\sinh r)$. Its minimum is at $4t^2\tanh r\,\sinh^2 r=W^2$, exactly the upper band edge from (C1). The negative side follows by symmetry. This proves the interior formula, with zero density outside and continuous vanishing at the edges. For fixed $t,W>0$ no real boundary value of $\zeta$ is in the clean band. In particular the densities can be taken continuous on the compact spectrum.

Let $q=\operatorname{Im}\zeta>0$, $d=1/m$, and write
$$
 P(\zeta)=\int\frac{j(p)^2}{\zeta-\epsilon(p)}\,\frac{dp}{2\pi}
 =\zeta-d .
$$
Here $j^2=4t^2-\epsilon^2$. The identity
$(\operatorname{Im}G)^2=(|G|^2-\operatorname{Re}G^2)/2$ gives
$$
 \begin{aligned}
 2\pi^2 K(E,E)
 &=-\operatorname{Im}P/q+\operatorname{Re}P'(\zeta)
 =\operatorname{Im}d/q-\operatorname{Re}(\zeta/d)\\
 &=\coth r-\frac{\sinh r\cosh r}{\sinh^2 r+\sin^2\theta}
 =\frac{4t^2}{W^2}\sin^2\theta .
 \end{aligned}
\tag{C2}
$$
Thus $K(E,E)$ is even and nonincreasing with $|E|$, including outside the band. At the centre $\zeta=i\Gamma$, so
$$
 \rho(0)=\frac{1}{\pi\sqrt{4t^2+\Gamma^2}},\qquad
 K(0,0)=\frac{2t^2}{\pi^2 W^2}.
\tag{C3}
$$

## D. Midpoint covariance, exact DC formula and inequality

Write $\psi(x)=1/(2\cosh(x/2))$. Fermionic thermal contractions in a one-particle eigenbasis give
$$
 \begin{aligned}
 C_b&=\int \psi(bE)^2\rho(E)\,dE,\\
 C_b V_b^2&=\iint \psi(bE)\psi(bE')K(E,E')\,dE\,dE',\\
 C_b\,\frac{d\nu_b}{d\omega}(\omega)
 &=\int\psi(bE)\psi(b(E+\omega))K(E,E+\omega)\,dE .
 \end{aligned}
\tag{D1}
$$
Indeed the variance of each occupation is $f_E(1-f_E)=\psi(bE)^2$ for $f_E=(1+e^{bE})^{-1}$. For a current matrix element between energies $E,E'$, the connected contraction at the midpoint weights its absolute square by $f_E(1-f_{E'})e^{b(E-E')/2}=\psi(bE)\psi(bE')$. The thermodynamic limits of these expressions follow from the compact limiting laws and bounded continuous Fermi weights. Reflection of energy is a symmetry of the averaged model by the staggered transformation and reversal of the Gaussian matrices. With zero chemical potential the charge and energy cross response vanishes by this symmetry.

The Kubo measure has the same continuous density at zero since $\phi(0)=1$. The integral of the Poisson kernel in (2) is $\pi$, giving
$$
 C_b D_b=\pi\int\psi(bE)^2 K(E,E)\,dE .
\tag{D2}
$$
This is a separate transport calculation.

For each $p$ use weighted Cauchy–Schwarz on $\int \psi(bE) A_p(E)\,dE$, then integrate with weight $j(p)^2$. Since $\int\psi=\pi$ and $\int\psi^2=1$,
$$
 C_b V_b^2
 \le \frac{\pi}{b}\int\psi(bE)K(E,E)\,dE
 \le \frac{\pi^2}{b}\int\psi(bE)^2 K(E,E)\,dE .
\tag{D3}
$$
For the second inequality take the probability density $b\psi(bE)/\pi$. Under this law $\psi(bE)$ and $K(E,E)$ have nonnegative covariance, since both decrease with $|E|$ by (C2). This follows by integrating the product of differences for two independent draws. The mean of $\psi(bE)$ is $1/\pi$. Equations (D2) and (D3) prove (A1). The comparison step only needs a positive Gram kernel and the stated covariance sign.

Scale both energies by $b$ in (D1) and the one energy in (D2). Boundedness, continuity at zero and dominated convergence yield
$$
 bC_b\to\rho(0),\quad
 b^2 C_b V_b^2\to\pi^2 K(0,0),\quad
 b C_b D_b\to\pi K(0,0).
\tag{D4}
$$
Substitution gives (A2). This proves sharpness, and also distinguishes the thermal time from the interpolation freedom of the original formula. **At fixed midpoint observable** the ratio $D_b/(bV_b^2)$ tends to $1/\pi$. Replacing $b$ by a time asymptotically larger by an unbounded factor would violate any such inequality with fixed positive constant. Changing the observable together with the time in (3) is a different operation.

## E. Check using a density perturbation

For the density insertion $B=e^{iQx}$ in (B3), translation covariance makes the diagonal contribution a scalar times $B$. The resulting density resolvent trace against $B^*$ is
$$
 \frac{B_Q}{1-W^2 B_Q},\qquad
 B_Q=\int G_{p+Q/2}(z)G_{p-Q/2}(w)\,\frac{dp}{2\pi}.
$$
First obtain this by the series argument, then continue analytically. For nonzero imaginary parts $|W^2B_Q|<1$ by strict (B4) and Cauchy–Schwarz. Take $z=i\lambda/2$, $w=-i\lambda/2$. Subtraction of the two one-resolvent equations gives
$1-W^2 B_0=(w-z)/(\zeta(w)-\zeta(z))\sim\lambda/(2\Gamma)$.
Differentiating the smooth momentum functions and integrating by parts gives
$$
 B_0-B_Q=\frac{Q^2}{2}\int j(p)^2|G_p(i0)|^4\,\frac{dp}{2\pi}
 +o(Q^2)
$$
as $Q,\lambda\to0$ since the band-centre width is positive. By (B5), the integral is $\pi^2 K(0,0)/\Gamma^2$. Consequently
$$
 2\Gamma(1-W^2 B_Q)=\lambda+(2t^2/\Gamma)Q^2+o(\lambda+Q^2).
$$
The band-centre density pole agrees with the low-temperature transport coefficient obtained separately in (A2). Energy sectors need not diffuse at the same rate. We do not infer a single exact diffusion pole for the entire finite-temperature density, or interchange the infinite-orbital and DC limits.

## F. Boundary of the conclusion

The estimate addresses the elastic-disorder test in a concrete local fermion model. It makes no claim of sustained conduction for a one-dimensional chain with a fixed finite number of orbitals. The independent midpoint speed alone cannot work without hypotheses. A periodic array of disconnected equal hopping dimers at half filling has nonzero intradimer current matrix elements between levels $-t,t$ and positive charge variance for finite $b$. The midpoint speed is positive, while the spectrum is supported at $\pm 2t$ so (2) vanishes. The original moment prescription correctly assigns zero in this example. The full physical question for general interacting systems remains open.
