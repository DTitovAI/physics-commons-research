# Return to the mean-force state through a resonant contact

Denis Titov · Physics Commons PC-1382

## Result

A finite interacting fermion sample is coupled to one thermal lead. The hopping across the contact can be comparable with the hopping inside the lead. The test below uses a matrix of *one-sided absolute return integrals on the interaction orbitals*. It puts a smallness condition on the residual many-body interaction. The hopping to the bath is included exactly in the one-particle propagator.

As a worked example, take a spinful chain, with the three sites 0, 1, 2 as sample and the remaining half-line as reservoir. The hopping is $J>0$ except on the bond 2–3, where it is $\lambda J$. The sample interaction acts on the orbital $f=(e_2-3e_0)/\sqrt{10}$. At every finite positive inverse temperature the reduced state returns to the interacting equilibrium marginal throughout

$$
\frac34\le\lambda^2\le\frac43,\qquad
\left\{\begin{array}{ll}
|U|\le J/5 & \text{for }U n_{f\uparrow} n_{f\downarrow},\\
|U|\le 4J/15 & \text{for }U (n_{f\uparrow}-1/2)(n_{f\downarrow}-1/2).
\end{array}\right. \tag{1}
$$

The upper hopping endpoint has two band-edge resonances. A test requiring absolute integrability at every sample site fails there. No assertion is made that (1) is optimal. The reservoir and the sample have fixed Hamiltonians as $\lambda$ varies. All modes belong to the same CAR algebra, with the sample modes ordered first when forming a reduced density matrix. We use $\hbar=1$.

## 1. A sufficient condition

Use a bounded self-adjoint one-particle Hamiltonian $h=h_S\oplus h_B+\lambda v$ on $\mathfrak h_S\oplus\mathfrak h_B$, with $\dim\mathfrak h_S<\infty$ and finite-rank contact $v$. Put the finite, self-adjoint, even interaction $W$ in the sample. The dynamics $\alpha_t$ of $d\Gamma(h)+W$ is the bounded perturbation of the free dynamics $\alpha^0_t$. In annihilator column notation the latter acts by $G(t)=e^{-ith}$. Assume $h$ has purely absolutely continuous spectrum. The following sufficient test is at each value of $\lambda$.

Choose orthonormal orbitals indexed by $F$ supporting $W$. Write $b_i=[c_i,W]$ on $F$. Use a nonnegative matrix $L$ such that for two copies $c,c'$ of these CAR generators in any common unital algebra of operators,

$$
\|b_i(c)-b_i(c')\|\le \sum_{j\in F} L_{ij}\|c_j-c'_j\|.
$$

For example, telescope the finite polynomial products, using the equality of distances for adjoints. Set

$$
R_{ij}=\int_0^\infty |G_{ij}(u)|\,du \quad(i,j\in F).
\qquad R_{ij}<\infty,\quad \rho(RL)<1. \tag{2}
$$

Here $\rho$ denotes spectral radius. No integrals involving a vector outside $F$ enter (2). Under (2) the interacting and free dynamics are conjugate by a norm scattering automorphism. This implies the following trace-norm assertion for PC-1382.

Let $\omega$ be the coupled interacting equilibrium at inverse temperature $\beta\in(0,\infty)$, and $\tau_{\rm MF}=\omega|_S$. Use any of the following preparations, or norm limits of them.

* Use $\omega$ and make any local preparation $\eta(A)=\sum_\ell\omega(B_\ell^* A B_\ell)/\sum_\ell\omega(B_\ell^* B_\ell)$ with a finite list and positive denominator. This includes postselection.
* Apply the same rule to the uncoupled thermal lead times the tracial sample. This includes an arbitrary initial sample density matrix times the thermal lead, by taking a suitable square root on the sample. The lead state is even, so the product is well-defined.

Then $\|(\eta\circ\alpha_t)|_S-\tau_{\rm MF}\|_1\to0$. Limits are taken in the infinite lead, followed by $t\to+\infty$. The argument also works with standard charge superselection imposed.

## 2. Convergence in operator norm

Define $\gamma_t=\alpha^0_{-t}\circ\alpha_t$. Variation of constants in the annihilator equation gives, for $i\in F$,

$$
\gamma_t(c_i)=c_i-i\sum_{j\in F}\int_0^t
G_{ij}(u)\,\alpha^0_{-u}\big(\gamma_{t-u}(b_j)\big)\,du . \tag{3}
$$

Indeed $[c_j,W]=0$ off the support by evenness. Equivalently, differentiate $\alpha_{t-u}(\alpha^0_u(c_i))$ in $u$ and integrate. This derivation also justifies (3) for a bounded one-particle operator on an infinite space.

Let $d_i=\lim_{T\to\infty}\sup_{t,s\ge T}\|\gamma_t(c_i)-\gamma_s(c_i)\|$, which exists in $[0,2]$. Subtract (3) at $t,s$. On $[0,A]$ the distances in the integrands are bounded by the corresponding tail diameters starting at $T-A$. The remaining integrals are bounded by $2\sum_j\|b_j\|\int_A^\infty |G_{ij}|$. First send $T$ and then $A$ to infinity. This gives $d\le RLd$. The nonnegative inverse $\sum_{n\ge0}(RL)^n$ forces $d=0$.

The set of elements on which $\gamma_t$ converges in norm is a closed unital star subalgebra. It is invariant under $\alpha_s$ for every real $s$ by $\gamma_t\alpha_s=\alpha_s^0\gamma_{t+s}$. It contains the free translates of the support generators as well. Indeed, before applying $\alpha^0_{-t}$ in (3), solve the variation-of-constants identity for $\alpha_t^0(c_i)$ in terms of $\alpha_t(c_i)$ and interacting translates of the $b_j$. The same oriented integral works at negative $t$. The free translates generate the CAR algebra on the closed cyclic span of $F$ under $h$. On its orthogonal complement the dynamics coincide since this subspace reduces $h$ and $W$ is even and supported on $F$. This proves convergence on the full algebra.

For surjectivity put $\delta_t=\alpha_{-t}\alpha_t^0$. The norm of its derivative on $c_i$, $i\in F$, is at most $\sum_{j\in F}|G_{ij}(t)|\|b_j\|$ by the commutator product rule. Thus $\delta_t$ converges there, and also on all free translates by $\delta_t\alpha_s^0=\alpha_s\delta_{t+s}$. The same cyclic-span argument gives convergence everywhere. Pass to the limit in $\delta_t\gamma_t=\gamma_t\delta_t=1$ using isometry. Hence $\gamma=\lim\gamma_t$ is an automorphism, with $\gamma\alpha_s=\alpha_s^0\gamma$.

## 3. Identification and relaxation of the marginal

The free CAR dynamics has the unique finite-temperature KMS state $\omega_0$ with covariance $f_\beta(h)=(1+\exp(\beta h))^{-1}$ at chemical potential zero. This standard fact also follows by moving one annihilator around a KMS expectation of a monomial, anticommuting it back to its initial position and solving with $1+\exp(\beta h)$ for even monomials. For odd length the same recursion uses $1-\exp(\beta h)$, whose range is dense by absence of a zero eigenvector, and starts with a vanishing one-point function. Wick's formula gives the solution. See also the free and perturbed KMS discussion in [Cornean, Moldoveanu and Pillet](https://arxiv.org/pdf/1305.4410).

Intertwining therefore gives the unique KMS state $\omega=\omega_0\circ\gamma$. For the half-line example it also identifies the thermodynamic limit of finite-volume equilibrium marginals. In fact the free dynamics of open finite sections converges on local elements uniformly on compact real time intervals by the power series for bounded one-particle evolution. The bounded perturbation series preserves this convergence. Any weak-star accumulation point of the Gibbs states satisfies the KMS boundary identities by smearing one observable with a Gaussian in real time. Its imaginary translate is obtained by shifting the Gaussian kernel by $i\beta$, still integrable, so dominated convergence works on both boundaries. The Gaussian smears give a dense analytic core and the KMS strip bound passes to the limit. Uniqueness identifies every accumulation point.

For a local perturbation of $\omega$, transport all operators by $\gamma$. Absolute continuity and Riemann–Lebesgue make all free two-point contractions between fixed and time-translated fields vanish. In Wick expansions of $\omega_0(D^*\alpha_t^0(A)D)$ the surviving terms factor into $\omega_0(D^*D)\omega_0(A)$, since an even middle block contributes a positive crossing sign and an odd block cannot pair internally. Approximation by polynomials gives the result for arbitrary algebra elements.

For the second preparation use $\|\alpha_t(A)-\alpha_t^0(\gamma(A))\|\to0$. The initial unperturbed covariance $Q=\tfrac12 I_S\oplus f_\beta(h_B)$ differs from $f_\beta(h)$ by a compact operator, by polynomial approximation and the finite rank of the contact and sample. Since $e^{ith}g$ tends weakly to zero, the compact difference contributes zero in the limit to every translated two-point contraction. Mixed contractions with fixed fields again vanish. Wick expansion and approximation now give the same limiting state. Finally, convergence on all matrix units of the fixed finite sample implies trace-norm convergence. No mixing assumption on the *interacting* dynamics was made.

## 4. The coefficient for a Hubbard orbital

For a spin-independent reference with identical diagonal propagators on the two contact spin modes and zero cross propagators, $R=I_f\,1_{2\times 2}$ with $1_{2\times 2}$ the identity and $I_f=\int_0^\infty |G_{ff}(t)|dt$ per spin. Write $W=U(n_\uparrow-a)(n_\downarrow-a)$ with $a=0$ or $1/2$. Then $b_\sigma=U c_\sigma(n_{\bar\sigma}-a)$.

For two annihilators $c,c'$ the projections $p=c^*c$ and $p'=c'^*c'$ obey $\|p-p'\|\le\|c-c'\|$. In fact $\|p(1-p')\|=\|c(1-p')\|\le\|c-c'\|$, and the exchanged inequality also holds. Squaring $p-p'$ in the two blocks of $p$ gives the maximum of the two squared norms. Thus the diagonal and off-diagonal entries of $L$ can be taken as $|U|(1-a)$ and $|U|$, respectively. Condition (2) becomes

$$
(2-a)|U| I_f<1. \tag{4}
$$

**Comparison with existing sufficient conditions.** A local $L^1$ condition and a small-interaction scattering theorem are established results. For the *uncentered* single monomial, equations (1.13)–(1.16) and Theorem 1.6 of [Central limit theorem for locally interacting Fermi gas](https://web.ma.utexas.edu/mp_arc/c/08/08-115.pdf) give $n_V=2$, $K_V=1$, $\ell_V=2 I_f$ with unit orbitals. The displayed sufficient coefficient there is $(4/27)/(4\ell_V)=1/(54 I_f)$. The radius for the scattering conclusion from (4) is $1/(2 I_f)$, 27 times that particular radius, with a strict inequality. The comparison concerns that formula and that representation of the interaction. It is not a claim of optimality or of all the stronger integrated commutator and fluctuation conclusions of the earlier work. In our example the free translates of the two $f$ modes have dense span since their spectral multiplier below vanishes only at the endpoints. Finite linear combinations of translates therefore give the dense integrable subspace of the earlier assumption (A).

## 5. Contact interval including the resonant endpoint

Set $J=1$, $s=\lambda^2$. Sites have zero potential and the two spin chains have identical hopping. For one spin let $m(z)=(z-\sqrt{z^2-4})/2$ be the surface resolvent of the uniform tail, with $m(z)\sim1/z$. Eliminating the tail leaves a diagonal self-energy $s m(z)$ on site 2. Expanding the resulting three-site determinant gives

$$
d(z)=z(z^2-2)-s m(z)(z^2-1).
$$

For real $|E|<2$ put $x=E^2$, $v=1-x/4$. Then

$$
D=|d(E+i0)|^2=x(x-2)^2-sx(x-2)(x-1)+s^2(x-1)^2.
$$

The imaginary part of $d$ can vanish in the interior only at $E=\pm1$ where its real part is nonzero. The boundary-site density is $\rho_0=s\sqrt v/(\pi D)$ by the imaginary part of the Schur inverse, since the 0–2 cofactor has magnitude one.

There are no eigenvalues outside the band for $0<s\le 4/3$. Indeed with $w=m(z)$, $z=w+w^{-1}$, one has $w^3 d(z)=1-(s-1)(w^2+w^4+w^6)$. For real $|z|>2$ one has $0<|w|<1$, giving a positive right side. At $\pm2$ the tail solutions are constant or linear up to alternating signs, hence no nonzero solution is square summable. The resolvent boundary is smooth in the band interior, and there is no support for a singular continuous part apart from the two endpoints, a finite set. The site $e_0$ is cyclic by the nonzero off-diagonal recurrence. This proves absolute continuity of $h$. At $s=4/3$, $D=16v+O(v^2)$ at either edge, so $\rho_0$ is unbounded there. Its return cannot be absolutely integrable, since Fourier inversion would give a bounded continuous density. This is where the all-energy inverse condition (SPv) of [Cornean et al.](https://arxiv.org/pdf/1305.4410) fails.

In contrast $f=(h^2-4)e_0/\sqrt{10}$ for every contact in this family. Its probability density is

$$
\rho_f(E)=\frac{8s}{5\pi}\frac{v^{5/2}}{D},\qquad |E|<2. \tag{5}
$$

It extends by zero to an $H^1$ function even at resonance, since there it vanishes as $v^{3/2}$. For $R_0=\pi\rho_f$, Cauchy–Schwarz with weight $1+t^2$, symmetry and Plancherel give

$$
I_f^2\le\frac{\pi}{2}\int_0^\infty (1+t^2)|G_{ff}(t)|^2dt
=\int_0^2\big(R_0^2+(\partial_E R_0)^2\big)\,dE. \tag{6}
$$

## 6. Reproducible rational bound

The short program [verify.py](verify.py) certifies the last integral uniformly. Here are the details needed to audit the certificate. Set $u=E/2$, $y=(12s-9)/7$ on the unit square, $C=8s/5$ and $J_0=-5uD-v\partial_uD$. In these variables the integrand is $N/B$ with

$$
N=C^2\left(v^5D^2+\frac14 v^3J_0^2\right),\qquad B=D^4.
$$

Expand both in the common Bernstein bidegree $(24,8)$. A monomial $u^i y^j$ has coefficient $\binom{k}{i}\binom{\ell}{j}/(\binom{24}{i}\binom{8}{j})$ at position $(k,\ell)$, with zero when out of range. Split by midpoint de Casteljau into 16 equal $y$ strips and 64 equal $u$ intervals. All denominators in the coefficient arrays are cleared with a common positive scale, with identical binary scaling for numerator and denominator on subdivision.

On each box the program checks $b_{k\ell}\ge0$ and $n_{k\ell}\le0$ whenever $b_{k\ell}=0$. Otherwise it rounds the ratio $n_{k\ell}/b_{k\ell}$ up to a multiple of $2^{-24}$ and takes the largest bound, including zero. Nonnegative Bernstein basis functions prove the pointwise inequality wherever $D>0$. The corner with $D=0$ has zero integration measure and is treated by the one-sided extension above. Sum the 64 bounds times $2/64$ within each strip, then take the maximum. This yields

$$
I_f^2\le \frac{1519925751}{268435456}<\frac{25}{4}.
$$

The bound is strict relative to $25/4$, allowing the interaction endpoints in (1). Restoring $J$ divides the time integral by $J$. This proves (1) by (4). The mechanism is a zero in the form factor of the interacting orbital, with neither a change of orbital as the contact varies nor removal of any sample modes from the claimed reduced state.

The question on [mean-force Gibbs relaxation](https://arxiv.org/abs/2110.01671) asks for sufficient physical hypotheses. The answer above concerns one class of fermionic reservoirs at finite coupling. It supplies neither a universal criterion for all thermal media nor a bound on the optimal thermalization time.
