# A prekinetic lower bound for the two-sided diffusive onset time

## Result and scope

Use $\hbar=k_B=1$ and lattice spacing one. On $\mathbb Z^d$ take one spinless fermionic orbital per site, a number-conserving one-band hopping Hamiltonian $H_0$ with real nonconstant trigonometric-polynomial dispersion $E(p)$, and a fixed translation-invariant, finite-range, self-adjoint, number-conserving interaction $V$. The hopping amplitudes need not be real. Include any fixed chemical potential in $E$. Let $H_\lambda=H_0+\lambda V$. Use the grand canonical Gibbs state at fixed $0<T=1/\beta<\infty$, obtained as a thermodynamic limit of periodic tori. The density is $n_x=c_x^\dagger c_x$, centered at its own Gibbs mean for each coupling. Use the thermodynamic susceptibility, i.e. $T\chi_\lambda$ is the zero-wave-vector static fluctuation per volume.

**Theorem.** Fix $0<\epsilon<1$ and $\eta>0$. Suppose the two-sided density correlator

$$
 F_\lambda(t,x)=\operatorname{Tr}(\rho_\lambda^{1/2}\delta n_x(t)\rho_\lambda^{1/2}\delta n_0)
$$

(infinite volume understood) obeys, at all times $t>\tau_\lambda$ and sites $|x|^2\le4\eta D_\lambda t$,

$$
 |F_\lambda(t,x)-G_\lambda(t,x)|\le\epsilon G_\lambda(t,x),\qquad
 G_\lambda(t,x)=T\chi_\lambda(4\pi D_\lambda t)^{-d/2}
 \exp[-|x|^2/(4D_\lambda t)]
$$

for some $0<D_\lambda<\infty$ independent of $t$. Then

$$
 \liminf_{\lambda\downarrow0}\lambda\,\tau_\lambda>0 .
$$

In particular the equilibration time defined with the additional time-derivative test satisfies the same bound. The result permits arbitrary coupling dependence of the diffusivity. It is conditional on the stated onset criterion, with infinite onset time allowed. It gives neither diffusion itself nor the full kinetic timescale. The proof below is for the stated lattice class only.

## 1. Uniform thermal estimates for bilinears

Work first on a periodic torus with $M$ sites, using normalized expectation $\langle\cdot\rangle_\lambda$, centering $\mathcal C_\lambda A=A-\langle A\rangle_\lambda I$ and norm $\|A\|_{2,\lambda}^2=\langle A^\dagger A\rangle_\lambda$. Write

$$
 B(A)=\sum_{i,j} A_{ij} c_i^\dagger c_j,\qquad
 \|A\|_{\rm HS}^2=\sum_{i,j}|A_{ij}|^2 .
$$

The following constants are independent of the torus and of sufficiently small $\lambda\ge0$:

$$
\begin{aligned}
 \|\mathcal C_\lambda B(A)\|_{2,\lambda}
 +\|\mathcal C_\lambda[V,B(A)]\|_{2,\lambda}
 &\le C\|A\|_{\rm HS},\\
 |\operatorname{Cov}_\lambda(B(A),B(D))-
   \operatorname{Cov}_0(B(A),B(D))|
 &\le C\lambda\|A\|_{\rm HS}\|D\|_{\rm HS}.
\end{aligned}
\tag{1}
$$

Here $\operatorname{Cov}_\lambda(X,Y)=\langle X^\dagger Y\rangle_\lambda-\overline{\langle X\rangle_\lambda}\langle Y\rangle_\lambda$.

**Static input.** We use [Salmhofer, Theorem 1, equations (17)–(20) and the following remarks](https://arxiv.org/abs/0809.3517). For each fixed field order the equal-time truncated fermionic kernels are absolutely summable over all but any one argument, uniformly in that argument and volume. Their differences from the free kernels have the same bound times $O(\lambda)$. For order two this uses (20) and the free covariance, and reversing order uses the CAR. For order at least four use (19) and free Wick factorization. Odd truncations vanish. The theorem covers unordered fields.

To check uniformity, expand the finite-range local interaction in normal ordered monomials. Its constant part can be dropped. Its interaction norm (18) at any fixed weight is bounded uniformly by finiteness of the shapes and the number of terms through each site, then multiplied by $\lambda$. The free determinant bound is uniform on translation-invariant tori (remark 3). At fixed finite $\beta$ the imaginary-time momentum kernels are analytic in a common narrow strip with a uniform bound for imaginary times on either side of their jump. Indeed the only thermal denominator is $1+e^{-\beta E(p)}$, bounded away from zero on the real torus, and the exponential numerators have bounded time parameter. Exponential Fourier decay and periodization give a uniform spatial sum. The jump is a local delta. Thus the time-integrated decay constant (15) is uniformly bounded, and the smallness condition holds at sufficiently small coupling. No uniformity as $T\downarrow0$ is needed.

**From fields to (1).** For either bilinear or commutator the term at $i,j$ is a bounded finite sum of products $X_iY_j$ of odd local monomials with fixed offsets. For the commutator use $[V,c_i^\dagger]c_j+c_i^\dagger[V,c_j]$ and the fact that disjoint even terms commute. This representation also applies to overlapping supports.

Consider the matrix indexed by $(i,j),(k,l)$ of covariances of such products. In a truncated-field expansion use four groups for the four odd monomials, in their actual operator order. Connect groups whenever a truncation touches both. Terms separating the first pair from the last pair cancel by centering. Their signs factor because the pair products are even. No group can be isolated, since odd fields cannot partition internally into even blocks. Each remaining connected component therefore meets both pairs (one connected component or two cross pairs).

Fix $i,j$. The absolute sum over $k,l$ in any such term is bounded uniformly. To see this, in each component start at the fixed groups and select truncations successively that attach new groups to reached ones. Each selected factor is a kernel whose sum over its new anchors is bounded by the rooted absolute sum above. Repeated positions impose restrictions on that sum, since one chosen field coordinate per new anchor recovers that anchor up to a fixed offset. Bound unused factors by suprema and sum the selected factors in reverse discovery order. This argument treats the four groups as labelled even when positions coincide. Fixing $k,l$ instead gives the other Schur bound. Telescoping products of truncated kernels gives the same row and column bounds times $O(\lambda)$ for the covariance difference, since one factor is replaced by its difference. Schur's test proves (1).

## 2. Dynamic comparison, including the two-sided ordering

Set $N_k=M^{-1/2}\sum_x e^{-ik\cdot x} n_x$. This is $B(A_k)$ with $\|A_k\|_{\rm HS}=1$. Let $\alpha_\lambda^t$ be real-time Heisenberg evolution. The free orbit of $N_k$ remains a bilinear with unit coefficient norm by one-particle unitary conjugation. Duhamel's formula gives

$$
 \alpha_\lambda^t(N_k)-\alpha_0^t(N_k)
 =i\lambda\int_0^t\alpha_\lambda^{t-u}([V,\alpha_0^u(N_k)])\,du .
$$

Center this **difference** in the interacting state. Stationarity makes the outer evolution an isometry preserving centering, so (1) bounds its centered norm by $C\lambda |t|$. Define the connected symmetrized correlator $S_\lambda(t,k)$ by the expectation of half the anticommutator of the centered $\alpha_\lambda^t(N_k)$ and centered $N_{-k}$. Replace the first evolution by the free one using Cauchy-Schwarz (also use $-k$ for adjoints), then replace the state and centering by the free ones using the covariance difference in (1). This gives

$$
 |S_\lambda(t,k)-S_0(t,k)|\le C\lambda(1+|t|).
$$

The spatial transform $\widehat F_\lambda(t,k)$ of the two-sided function uses the same normalized modes by translation invariance. In the energy basis an ordered pair with Gibbs weights $w_a,w_b$ has coefficient $\sqrt{w_aw_b}$ instead of $(w_a+w_b)/2$. Their ratio is $\operatorname{sech}(\beta(E_a-E_b)/2)$. Consequently

$$
 \widehat F_\lambda(t,k)
 =\int_{\mathbb R}\frac{1}{\beta}\operatorname{sech}(\pi u/\beta)
 S_\lambda(t-u,k)\,du .
$$

The kernel has mass one and finite first moment. In particular, uniformly in $k,M$,

$$
 |\widehat F_\lambda(t,k)-\widehat F_0(t,k)|\le C'\lambda(1+|t|).
\tag{2}
$$

At $k=0$ the number mode is conserved, so $T\chi_\lambda=T\chi_0+O(\lambda)$ in the limit. The static expansion above also gives spatial absolute summability for the local density covariance. Alternatively take (2) at zero mode using the periodic fluctuation definition of susceptibility.

For every fixed smooth compactly supported $f$ on $\mathbb R^d$ and every $R>0$, (2) implies in the thermodynamic limit

$$
 \left|\sum_{x\in\mathbb Z^d}f(x/R)(F_\lambda-F_0)(t,x)\right|
 \le C_f\lambda(1+|t|).
\tag{3}
$$

Indeed, for fixed $t,R$ take the torus large enough to contain the test support. The multiplier bound is times the normalized momentum-grid mean absolute value of $\sum_x f(x/R)e^{ik\cdot x}$. This mean tends to the corresponding Brillouin-zone integral. By Poisson summation its normalized integral is bounded by $(2\pi)^{-d}\int|\widehat f(q)|\,dq$, independently of $R$ (periodize $R^d\widehat f(Rk)$). Thus we can choose any scale after taking infinite volume. This avoids an error proportional to the volume of a diffusive region.

## 3. Ballistic motion at zero coupling

Let $w(p)=[2\cosh(\beta E(p)/2)]^{-1}$ and integrate with normalized measure $dp/(2\pi)^d$ on the Brillouin zone. Free Wick contraction with the half thermal separation yields

$$
 F_0(t,x)=\left|\int e^{ip\cdot x-itE(p)} w(p)\,\frac{dp}{(2\pi)^d}\right|^2 .
$$

The two cross contractions have weights $n_F(E)e^{\beta E/2}=(1-n_F(E))e^{-\beta E/2}=w$. The disconnected contraction cancels. Total mass is $m=T\chi_0=\int w^2\,dp/(2\pi)^d>0$ by Parseval. As $t\to\infty$ the measures $\sum_x F_0(t,x)\delta_{x/t}$ converge weakly to the pushforward of $w^2 dp/(2\pi)^d$ by $\nabla E$. Indeed, the characteristic function at $q$ contains $w(p)w(p+q/t)$ and phase $t(E(p+q/t)-E(p))$. Apply dominated convergence. Some partial derivative of the nonconstant analytic dispersion is not identically zero, so its zero set has measure zero. The limiting velocity law has no atom at zero.

Thus for $0\le f\le1$ of compact support with $f(0)=1$, the free tested mass tends to zero if $R/t\to0$, and to $m$ if $R/t\to\infty$. For the first assertion use arbitrarily small fixed closed balls in velocity space and then shrink them. For the second use tightness and continuity at zero.

## 4. Two separated observations

Choose such a smooth $f$ supported inside $|y|<2\sqrt\eta$, sufficiently narrow that

$$
 I_f=(4\pi)^{-d/2}\int f(y)e^{-|y|^2/4}dy < (1+\epsilon)^{-1}.
$$

At $R=\sqrt{D_\lambda t}$ the diffusive tested mass is $T\chi_\lambda J(R)$, where

$$
 J(R)=(4\pi)^{-d/2}R^{-d}\sum_x f(x/R)e^{-|x|^2/(4R^2)}.
$$

This tends to $I_f>0$ for large $R$ and is bounded away from zero over *all* $R>0$ by the origin term on bounded intervals and this large-scale limit. The error criterion compares the actual tested mass to the diffusive one within factors $1\pm\epsilon$.

Suppose a sequence has $\lambda\tau_\lambda\to0$. Set $a=\max(1,\tau_\lambda+1)$ and $b=1/\lambda$. Take $t_1=a^{2/3}b^{1/3}$ and $t_2=a^{1/3}b^{2/3}$. Both eventually exceed the onset, go to infinity and obey $\lambda t_i\to0$ while $t_2/t_1\to\infty$. If $D_\lambda\le\sqrt{t_1t_2}$ on an infinite subsequence, use $t_2$ there. Then $R/t_2\to0$, so (3) and the free limit give zero tested mass in the limit, contradicting the positive diffusive lower bound. Otherwise use $t_1$, for which $R/t_1\to\infty$. The limiting mass is $m$ but the diffusive upper bound tends to $(1+\epsilon)m I_f<m$. This finishes the proof.

The argument uses neither a kinetic approximation nor positivity of the interacting correlator outside the observed cone. Dispersionless bands, continuum systems, bosonic models and general conserved observables remain outside this result.
