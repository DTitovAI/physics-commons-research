# Subsystem maximum entropy at strong coupling from explicit microscopic traces

Denis Titov · Independent researcher

## 1. Result and data

We answer the finite-volume construction in [PC-15137](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15137), motivated by question (h) in the outlook of [Trushechkin et al.](https://arxiv.org/abs/2110.01671). We give two ways of evaluating the **same** trial functionals. One uses only explicit replica traces with uniform error bounds. The other uses a one-copy initial value equation with a positive response matrix. Neither needs an inner optimization over density matrices, an equilibrium subsystem state or an operator of mean force.

Take a system $A$ of dimension $d$ and a bath $B$ of finite dimension, a temperature parameter $0<\beta<\infty$, and fixed microscopic Hermitian matrices
$$
 H=I_A\otimes H_B+K,\qquad K=H_A\otimes I_B+V,\qquad
 g_B=e^{-\beta H_B}/Z_B.
$$
Set $k_B=1$ and use nats. The size or commutators of $V$ are unrestricted. Assume the Hamiltonians do not themselves vary with temperature. We use the thermodynamic convention of **excess over the free reservoir**: subtract the bare bath energy and entropy from those of the coupled preparation. This is a specified physical convention among several in strong-coupling thermodynamics. Its entropy need not be nonnegative, or equal to the von Neumann entropy of the marginal. We write $S$ for von Neumann entropy and $D$ for relative entropy.

For any trial state $\rho$ on $A$, let $F_a$, $1\le a\le d^2-1$, be a traceless Hermitian Hilbert–Schmidt orthonormal basis, $r_a={\rm Tr}\rho F_a$, and
$$
 M_a=\frac1N\sum_{j=1}^N F_a^{(j)},\qquad
 P_N(\rho)=\sum_a (M_a-r_a I)^2,\qquad \lambda_N=N^{3/4}.
$$
The superscript denotes the indicated copy and identity elsewhere. Define only from the data above
$$
 L_N=\beta\sum_{j=1}^N H^{(j)}+N\lambda_N P_N(\rho),\quad
 Z_N={\rm Tr}\,e^{-L_N},\qquad \Gamma_N=e^{-L_N}/Z_N .
$$
This is a positive penalty on average system readings. There is no joint sharp measurement of the $M_a$ involved. The noncommuting terms are added **inside one exponential**. Our definitions are
$$
 \begin{aligned}
 U_\beta(\rho)&=\lim_{N\to\infty} U_N(\rho),&
 U_N(\rho)&=\frac{{\rm Tr}\,\Gamma_N\sum_j H^{(j)}}N-{\rm Tr}\,g_B H_B,\\
 \mathcal S_\beta(\rho)&=\lim_{N\to\infty}\mathcal S_N(\rho),&
 \mathcal S_N(\rho)&=\frac{\log Z_N+{\rm Tr}\,\Gamma_N L_N}{N}-S(g_B).
 \end{aligned}
 \tag{1}
$$
The control energy is excluded from the physical energy. The second expression is the entropy of the controlled copies per copy, with the bath subtraction. These are scalar traces of specified finite matrices. The basis choice cancels under real orthogonal changes. For example $\sum_a F_a\otimes F_a={\rm Swap}-I/d$, so only pair couplings of replicas and known sources on each system are required, with no interactions between distinct baths. This is an evaluation scheme, not an assertion of efficient scaling.

**Theorem.** The limits (1) exist uniformly on the full state space for a fixed finite bath, including rank-deficient trials. Put $p_\beta=\beta U_\beta-\mathcal S_\beta$. If $\rho_*$ denotes the desired reduced Gibbs state, then for every trial
$$
 p_\beta(\rho)-p_\beta(\rho_*)\ \ge\ D(\rho\Vert\rho_*)\
 \ge\ \tfrac12\|\rho-\rho_*\|_1^2.
 \tag{2}
$$
Consequently $\rho_*$ uniquely maximizes $\mathcal S_\beta$ under the single constraint $U_\beta(\rho)=u_\beta$, with the physically calibrated scalar
$$
 u_\beta=-\partial_\beta\log\left(\frac{{\rm Tr}\,e^{-\beta H}}{Z_B}\right).
 \tag{3}
$$
The scalar uses energy spectra alone. It can be supplied as thermodynamic data. Alternatively, at given $\beta$ one can maximize $\mathcal S_\beta-\beta U_\beta$ without supplying (3). There is no claim that varying an unrelated constraint value at the same $\beta$ generates a new physical temperature.

The free-energy estimate in §3 and the inverse response bound in §5 do not involve bath dimension or bath energy width at fixed $\|K\|$. These two statements do not imply uniform convergence of the separate reservoir-subtracted energies and entropies for arbitrary infinite baths.

## 2. Identification and uniqueness

For the proof only, for a joint state $\omega$ use the functional
$$
 \Phi_\beta(\omega)=\beta {\rm Tr}\,H\omega-S(\omega)+\log Z_B
 =\beta {\rm Tr}\,K\omega-S(A|B)_\omega+D(\omega_B\Vert g_B).
 \tag{4}
$$
Let $\omega_\rho$ minimize (4) subject to $\omega_A=\rho$, and write $p(\rho)=\Phi_\beta(\omega_\rho)$. Existence follows by compactness and a product trial, uniqueness by strict convexity. This constrained problem is an identification device. The evaluation of (1) uses explicit traces throughout. We prove below that the limits equal
$$
 U_\beta(\rho)={\rm Tr}\,H\omega_\rho-{\rm Tr}\,H_B g_B,\qquad
 \mathcal S_\beta(\rho)=S(\omega_\rho)-S(g_B).
 \tag{5}
$$

Since $S(g_B)=\beta{\rm Tr}\,H_Bg_B+\log Z_B$, (5) yields $p=p_\beta$. The unrestricted Gibbs state $\Omega=e^{-\beta H}/{\rm Tr}\,e^{-\beta H}$ realizes $\omega_{\rho_*}$ at $\rho_*=\Omega_A$. Subtracting its value from (4) gives exactly $D(\omega_\rho\Vert\Omega)$. Partial trace monotonicity and quantum Pinsker prove (2). Differentiating the scalar partition function ratio gives (3) and $U_\beta(\rho_*)=u_\beta$. On this constraint (2) is an entropy deficit bound. The equilibrium value is also
$$
 \mathcal S_\beta(\rho_*)=(1-\beta\partial_\beta)
 \log[{\rm Tr}\,e^{-\beta H}/Z_B].
$$
At zero interaction the minimizing extension is $\rho\otimes g_B$ by (4) and the mutual information identity. Thus the trial functionals reduce to ${\rm Tr}\,H_A\rho$ and $S(\rho)$. At arbitrary coupling, $\partial_\beta p_\beta(\rho)=U_\beta(\rho)$ at fixed $\rho$: compare (4) at the optimizers for $\beta$ and $\beta+h$ to bound the difference quotient from both sides. Compactness and uniqueness give convergence of the optimizers. In particular the two functions are related by the thermodynamic derivative even away from the equilibrium trial.

## 3. Uniform bounds for computing (1)

Take $d\ge2$; for $d=1$ there is only one trial and independent copies give (5) directly. Define
$$
 C=2\beta\|K\|+\log d,\quad
 e_N=\lambda_N d/N,\quad
 \delta_N=\min\!\left(1,\frac{\sqrt d}{2}\sqrt{\frac{C+e_N}{\lambda_N}}\right),
 \quad t_N=\min(1,\sqrt{\delta_N}+\delta_N/2),
$$
$$
 w(t)=2t(\beta\|K\|+\log d)+(1+t)h_2(t/(1+t)),\qquad
 r_N=e_N+w(t_N),
 \tag{6}
$$
where $h_2$ is binary entropy in nats. Here $e_N,\delta_N,t_N,r_N$ all tend to zero. The formula uses $\|K\|$ in operator norm. In particular $r_N=O(N^{-3/16}\log N)$ at fixed parameters.

**Product comparison.** By permutation symmetry take $\gamma=(\Gamma_N)_{A_1 B_1}$ and $\sigma=\gamma_A$. Put
$$
 b_N=\beta U_N-\mathcal S_N,\quad
 a_N=-N^{-1}\log Z_N+\log Z_B=b_N+\lambda_N{\rm Tr}\,\Gamma_N P_N .
$$
Entropy subadditivity gives $b_N\ge\Phi_\beta(\gamma)$. The variance inequality on each observable gives ${\rm Tr}\,\Gamma_N P_N\ge\|\sigma-\rho\|_2^2$, with $\|\cdot\|_2$ the Hilbert–Schmidt norm. The Gibbs identity tested on $\omega_\rho^{\otimes N}$ gives
$$
 \Phi_\beta(\gamma)+\lambda_N\|\sigma-\rho\|_2^2
 \le a_N\le p(\rho)+e_N .
 \tag{7}
$$
Indeed the product penalty before multiplying by $\lambda_N$ is $(d-{\rm Tr}\rho^2)/N$ since $\sum_a F_a^2=(d-1/d)I$. We used the upper bound $d/N$. In (4) conditional entropy is at most $\log d$, so $\Phi_\beta(\gamma)\ge-\beta\|K\|-\log d$. Conversely the product with $g_B$ gives $p(\rho)\le\beta\|K\|$. This proves $\delta=\|\sigma-\rho\|_1/2\le\delta_N$.

**Repair with fixed bath.** We describe how to correct any such marginal discrepancy by a channel on $A$. Let
$$
 M=\rho+(\sigma-\rho)_+=\sigma+(\rho-\sigma)_+,\qquad
 T=\sqrt{\rho}\,M^{-1/2},
$$
with the inverse on the support. Then $T^*T\le I$, $T M T^*=\rho$ and $T\sigma T^*\le\rho$. Put $q={\rm Tr}(\rho-T\sigma T^*)\le{\rm Tr}(M-\sigma)=\delta$. The operation
$$
 X\mapsto T X T^*+{\rm Tr}[(I-T^*T)X]\,\tau,\qquad
 \tau=(\rho-T\sigma T^*)/q
$$
uses any state for $\tau$ at $q=0$. It is trace preserving and completely positive. Applied locally to $\gamma$, it gives a state $\tilde\gamma$ with marginal $\rho$ and unchanged bath. Moreover
$$
 \|(T-I)\sqrt\sigma\|_2^2\le
 \|(T-I)\sqrt M\|_2^2
 =\|\sqrt\rho-\sqrt M\|_2^2\le {\rm Tr}(M-\rho)=\delta .
$$
The last inequality follows from operator monotonicity of the square root and taking the trace against $\sqrt\rho$. Expanding $T\gamma T^*-\gamma$ in two terms, trace Hölder bounds each by $\sqrt\delta$ (identities on $B$ suppressed). The replacement term has trace $q$. Thus $\frac12\|\tilde\gamma-\gamma\|_1\le t_N$.

**Cost and convergence.** In (4) the bath relative entropy is unchanged. The conditional entropy bound of [Winter, Lemma 2](https://arxiv.org/abs/1507.07775) gives
$$
 p(\rho)\le\Phi_\beta(\tilde\gamma)\le
 \Phi_\beta(\gamma)+w(t_N).
$$
It follows that
$$
 p(\rho)-w(t_N)\le \Phi_\beta(\gamma)\le b_N\le a_N\le p(\rho)+e_N,\quad
 \lambda_N{\rm Tr}\,\Gamma_N P_N\le r_N .
 \tag{8}
$$
Also $\Phi_\beta(\tilde\gamma)-p(\rho)\le r_N$. The midpoint of $\tilde\gamma,\omega_\rho$ is feasible. The defect of entropy concavity at that midpoint is the average of the two relative entropies to the midpoint, at least $\|\tilde\gamma-\omega_\rho\|_1^2/8$ by Pinsker. Consequently
$$
 \|\gamma-\omega_\rho\|_1\le 2t_N+2\sqrt{r_N},\qquad
 |U_N-U_\beta|\le \|H\|(2t_N+2\sqrt{r_N}).
$$
Here the right side in the energy comparison uses (5). Equation (8) gives the entropy error at most $\beta\|H\|(2t_N+2\sqrt{r_N})+r_N$. This proves (1) and (5) with computable moduli, including a pure trial, with no minimum-eigenvalue assumption. The finite traces may be enclosed to arbitrary precision by elementary matrix series; the bounds are conservative.


## 4. One-copy evaluation by a source path

The size of (1) grows exponentially. Here is a second evaluation using matrices no larger than the original system and bath together. It involves linear equations and integration of an initial value problem. There is no terminal parameter to guess and tune.

Compress to the support $P$ of $\rho$ on the system, of rank $r$, throughout this section. Every extension of $\rho$ is supported on $P\otimes I$ by positivity. Use the compressions of $H,K$, with $H_B$ unchanged. In particular the compression is done **before** exponentiation. For $r=1$ simply take the Gibbs state of this compressed Hamiltonian and use (5). For $r>1$ denote by $[X]_0$ subtraction of ${\rm Tr}(X)I/r$ on the support. For a traceless Hermitian source $Y$ define
$$
 G=Y\otimes I-\beta(I\otimes H_B+tK),\qquad
 \omega(t,Y)=e^G/{\rm Tr}\,e^G,\quad 0\le t\le1.
$$
For Hermitian observables define the real covariance
$$
 C_\omega(X,Z)=\int_0^1 {\rm Tr}\,[\omega^s X_c\,\omega^{1-s} Z_c]\,ds,
 \qquad X_c=X-{\rm Tr}(\omega X)I ,
$$
and similarly for $Z_c$. We suppress identities on the bath for local inputs. Compute $Y(t)$ by
$$
 Y(0)=[\log\rho]_0,\qquad
 C_{\omega(t,Y)}(X,\dot Y)=\beta C_{\omega(t,Y)}(X,K)
 \quad\text{for every traceless local } X.
 \tag{9}
$$
At every finite $Y$ this is a nonsingular real linear system for $\dot Y$. In an eigenbasis of $\omega$ the weights on centered entries are the strictly positive logarithmic means of its eigenvalues, with the continuous value on the diagonal. A zero quadratic form would force the local matrix to be scalar and hence zero.

Duhamel differentiation of the normalized exponential shows that the derivative of every local expectation is zero by (9). At $t=0$ the state is $\rho\otimes g_B$. Therefore the system marginal stays exactly $\rho$. At $t=1$, for any extension $\zeta$ of $\rho$, the difference of (4) at $\zeta$ and at the endpoint equals $D(\zeta\Vert\omega(1,Y(1)))$ because the local source term cancels. Thus the endpoint is exactly $\omega_\rho$ in (5).

### Continuation and an error check

Write $\mu$ for the smallest eigenvalue of $\rho$ on its support. The smooth vector field gives local existence. At a solution with marginal $\rho$, the source is a stationary point of
$$
 f_t(Y)=\log {\rm Tr}\,e^G-{\rm Tr}(\rho Y)-\log Z_B .
$$
Its Hessian is the positive covariance above. Hence $f_t(Y)\le f_t(0)\le\log r+\beta\|K\|$. Eigenvalue monotonicity gives
$$
 f_t(Y)\ge\lambda_{\max}(Y)-{\rm Tr}\rho Y-\beta\|K\|
       \ge \mu r\lambda_{\max}(Y)-\beta\|K\|.
$$
Trace zero implies $\|Y\|\le(r-1)\lambda_{\max}(Y)$. These bounds preclude escape on $[0,1]$, proving global existence. Convexity is used here to prove the estimate. Integrating (9) does not require minimizing $f_t$.

An arbitrary numerical endpoint $Y$ can be tested without knowing the exact answer. At $t=1$ set $\gamma=\omega(1,Y)$, $\sigma=\gamma_A$, $\delta=\|\sigma-\rho\|_1/2$, $t_0=\min(1,\sqrt\delta+\delta/2)$. The nonnegative relative entropy to $\gamma$ of any feasible extension gives a lower bound, while §3 gives the upper:
$$
 -f_1(Y)\le p(\rho)\le \Phi_\beta(\gamma)+w(t_0)
   =-f_1(Y)+{\rm Tr}\,Y(\sigma-\rho)+w(t_0).
 \tag{10}
$$
In fact $D(\omega_\rho\Vert\gamma)=p(\rho)+f_1(Y)$, so the width controls the error of the entire joint state by Pinsker. The interval collapses with the marginal residual along bounded source sequences. A rigorous numerical enclosure would require certified arithmetic.

## 5. A bath-independent conditioning bound on each face

For local traceless $X$ with $\|X\|_2=1$ set $v={\rm Tr}\,\omega X_c^2$. On the exact path $v\ge \mu$ since $\rho\ge\mu I$ on the support and subtracting a scalar cannot reduce the squared Hilbert–Schmidt norm of a traceless matrix. In the eigenbasis of $G$ let its eigenvalues be $g_i$ and those of $\omega$ be $p_i$. Set
$$
 w_{ij}=\tfrac12(p_i+p_j)|(X_c)_{ij}|^2,\qquad
 u_{ij}=|g_i-g_j|/2 .
$$
The weights sum to $v$ and
$$
 C_\omega(X,X)=\sum_{ij}w_{ij}\frac{\tanh u_{ij}}{u_{ij}},
 \qquad
 \sum_{ij} w_{ij}u_{ij}^2
 =\tfrac14 {\rm Tr}\,\omega[G,X]^*[G,X]
 \le (\|Y\|+\beta\|K\|)^2.
$$
The continuous ratio at zero is one. The bare bath Hamiltonian commutes with $X$, which removes its bandwidth from the estimate. For $u\ge0$, $\tanh u/u\ge1/(1+u)$ by $e^{2u}\ge1+2u$. Jensen for $1/(1+u)$ and Cauchy–Schwarz give
$$
 1\ge v\ge C_\omega(X,X)\ \ge\
 \frac{\mu}{1+(\|Y\|+\beta\|K\|)/\sqrt{\mu}}.
 \tag{11}
$$
The left bound uses $\|X\|\le1$. Together with §4 this controls inversion in an orthonormal traceless basis at fixed support and fixed $\mu$. It is not uniform when a positive eigenvalue tends to zero. The replica formula remains valid through that limit.

## 6. Scope and checks on the interpretation

The first construction only uses trial-state moments, the microscopic Hamiltonians and scalar traces. Even the cost $a_N$ used in (8) can be calculated from one partition function ratio with an explicit error bound. The second construction starts from a known product, applies a compensating local source, and removes the source from the reported physical energy. Both prescriptions agree on the thermodynamic excess functions (5), including interaction energy and the change in the bath. The penalty and source are evaluation devices.

In particular, input of a bare mean energy alone would in general give a different problem. The functions (1) are allowed to depend on the bath and on $\beta$. There is no assertion of an affine $U_\beta$, of nonnegative excess entropy, of concavity of the excess entropy by itself, or of a unique choice of strong-coupling bookkeeping. Strictness of the calibrated maximum follows directly from (2).

### An interacting example with a nontrivial energy surface

The calibrated energy constraint need not itself pick out the equilibrium state. Consider two qubits, Pauli matrices $X,Y,Z$, and
$$
 H=h(Z\otimes I+I\otimes Z)+vX\otimes X,\quad H_B=hZ,
 \qquad h>0,\quad v>0.
$$
In particular $v/h$ can be large and the field and interaction do not commute. Use local traceless sources $J=xX+yY+zZ$ and let $\gamma_J$ be proportional to $\exp(J\otimes I-\beta H)$. Put $\rho_J=(\gamma_J)_A$. The same relative entropy identity as in §4 gives $\gamma_J=\omega_{\rho_J}$. The map from sources to marginals is locally invertible at zero by positive definiteness of the covariance.

At zero source and with $E=\sqrt{4h^2+v^2}$, the two parity blocks have energies $\pm E$ and $\pm v$, respectively. Hence
$$
 m(\beta)={\rm Tr}(Z\rho_0)=
 -\frac{2h}{E}\frac{\sinh(\beta E)}{\cosh(\beta E)+\cosh(\beta v)} .
$$
This follows by differentiating the partition function with respect to $h$ and using interchange symmetry. The derivative of the displayed fraction has positive numerator
$$
 E+E\cosh(\beta E)\cosh(\beta v)-v\sinh(\beta E)\sinh(\beta v)>0 .
$$
Thus $m'(\beta)<0$. Commuting the mixed derivatives in $z$ and $\beta$ of the source log partition function shows that $\partial_z U_\beta(\rho_J)$ at zero equals $-m'(\beta)>0$. The free bath subtraction is independent of the source. The implicit function theorem now gives a two-dimensional surface $z=z(x,y)$ of nearby trials at exactly $u_\beta$. By (2) every other trial on that surface has strictly lower entropy. The scalar constraint leaves a genuine maximization even in this small example.

### Sequential cutoffs

If the finite-volume prescription uses a separable bath with trace-class $e^{-sH_B}$ on an open interval about $\beta$, $H_B$ lower bounded and $K$ bounded, the scalar prescription can also be read with a spectral cutoff taken first. For precision, take increasing finite spectral projections exhausting the bath, use compressions, and take the replica limit in each cutoff. The following argument identifies the limit on each fixed face without assuming convergence of entropy from trace norm alone.

Extend the compressed perturbations (including the local source on that block) by zero off the cutoff, keeping the bare bath Hamiltonian on the omitted block. For every fixed source the bounded perturbations converge strongly with a common norm bound. The corresponding normalized Gibbs operators converge in trace norm, and their partition functions converge. Indeed the heat operators converge strongly by the bounded perturbation expansion. The ordered energies converge termwise by min–max, using the bare eigenvector span as a form core and, on the omitted block, energies tending to infinity. For the compressed block this is precisely the Rayleigh–Ritz approximation of a compact-resolvent operator. Each ordered energy differs from the corresponding bare one by at most the common perturbation bound. Dominated convergence gives trace convergence and convergence of the first energy moments using the open interval assumption. For positive operators strong convergence plus convergence of traces gives trace-norm convergence by finite-rank truncation. The omitted block has vanishing Gibbs weight and energy contribution. The same proof applies along convergent source sequences by the vanishing operator-norm difference in the bounded terms.

By §4 the cutoff endpoint sources have a compact bound independent of the cutoff. Every convergent subsequence gives the prescribed marginal in the limit, and the relative entropy identity of §4 gives the same unique controlled state on that support (compare any two candidate limits). Energy and entropy converge by the first moment and log partition identities with the source contribution included in the latter. The unconstrained physical Gibbs state converges by the same argument. For states of finite bare energy the entropy is finite by the Gibbs bound, and (4) is unambiguous. Taking the relative entropy against the limiting controlled state identifies the unique minimizing extension in this class, with all its energy and entropy terms finite. Thus (2)–(5) hold for this sequential prescription as well. This extension invokes no limit of growing physical volume. Unbounded interactions and arbitrary infinite-volume bath limits are not covered.
