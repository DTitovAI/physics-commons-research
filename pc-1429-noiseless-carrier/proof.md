# Which part of a known bosonic state must be noiseless?

## 1. Answer and setting

We answer [PC-1429](https://openrsi.foundation/openrsi-physics/commons/p/PC-001429/), the known-state stabilization version of [Jacobs, Problem 11](https://arxiv.org/pdf/1304.0819). Initial preparation means that the plant state $\rho$ is supplied independently of the Gaussian resources. All plant states here are normal. There is no energy or moment assumption on $\rho$. Ideal quadrature eigenstates and initially shared non-Gaussian correlations with a memory are outside this preparation.

We give three tests.

1. From $\rho$ alone extract a unique smallest symplectic subspace $N$ carrying all its non-Gaussian dependence (§2). A finite-mode Gaussian channel $D$ with label matrix $X_D$ and added covariance $Y_D$ permits arbitrarily accurate Gaussian recovery of this **one known state** exactly when
   $$
   N\subset X_D(\ker Y_D). \tag{1}
   $$
   In that case there is even an exact Gaussian decoder. Otherwise the infimum trace error is positive (§4).
2. A fixed driven network has a necessary and sufficient asymptotic test on its plant transfer, covariance and displacement (§5). In particular, even return along a single unbounded sequence forces the same $N$ to travel as noiseless canonical modes at **all** intermediate times (§6). A finite-time matrix test can rule this out. No drift stability, periodicity, or bound on long-time gain is required.
3. An independent fixed inaccessible noise input must miss $N$ already at the starting time. For one non-Gaussian mode any nontrivial linear Lindblad noise of this kind excludes stabilization, even pure quadrature diffusion. In more modes it matters which part of the initial state is exposed (§7).

Use real Weyl labels, $W(z)=\exp(i z^T R)$, $[R_i,R_j]=iJ_{ij}$, $\Omega(v,w)=v^TJw$, and $\chi_\sigma(z)=\operatorname{Tr}(\sigma W(z))$. A Gaussian channel from input to output has the rule
$$
 \chi_{\rm out}(z)=\chi_{\rm in}(Xz)\exp(i l(z)-Y[z]/2),\qquad
 Y+\tfrac i2(J_{\rm out}-X^TJ_{\rm in}X)\succeq0, \tag{2}
$$
with real linear $l$, real symmetric $Y$, and $Y[z]=z^TYz$. Labels run backwards. See [Shirokov, §IV.2](https://arxiv.org/pdf/1212.2354) and [Weedbrook et al., §§II, V (109)](https://arxiv.org/pdf/1110.3234) for Gaussian channels and Gaussian unitaries, allowing for the quadrature convention. Symplectic direct sums give tensor factors after a Gaussian unitary. We write $E^\perp$ for **symplectic** orthogonality. In particular a factorization in these coordinates need not be apparent on the original modes.

## 2. Intrinsic subspaces from the known state

A subspace $E$ is a carrier if it is symplectic and the state splits on $E\oplus E^\perp$ as an arbitrary state times a Gaussian state. The full space always qualifies. The following construction uses the whole characteristic function. Put $\chi=\chi_\rho$ and let $H$ consist of the real directions $v$ for which
$$
 \chi(z+tv)=\chi(z)\exp\{it a_v-t b_v(z)-t^2 b_v(v)/2\}
 \quad (z\text{ arbitrary},\ t\in\mathbb R), \tag{3}
$$
with $a_v$ real and $b_v$ a real linear functional. This is a multiplicative identity, also at the zeros of $\chi$.

The parameters are unique by testing near zero. Applying two translations in both orders gives $b_v(w)=b_w(v)$ for $v,w\in H$. Composing with equal $t$ and rescaling $t$ proves that $H$ is linear and both parameters depend linearly on $v$. For $0\ne v\in H$ one has $b_v(v)>0$. Indeed $\chi$ vanishes at infinity for every normal state. To see this, approximate in trace norm by finite Fock matrices, whose Weyl transforms are polynomials times a decaying Gaussian, and use the uniform trace bound. Equation (3) at $z=0$ now gives strict positivity.

Define $L:H\to V$ into the full plant label space by $\Omega(Lv,z)=b_v(z)$. Starting with $H_0=H$, set $H_{j+1}=\{v\in H_j:Lv\in H_j\}$. The sequence stabilizes in at most $\dim V$ strict drops. Call the last space $G$. Then
$$
 N=G^\perp. \tag{4}
$$
Indeed for each nonzero $v\in G$ we have $Lv\in G$ and $\Omega(Lv,v)>0$. Thus $G$ is symplectic. For $v\in G,z\in G^\perp$ the cross term in (3) vanishes. This proves Gaussianity on $G$ and product factorization. Conversely for any carrier $E$, every direction in its Gaussian factor $E^\perp$ satisfies (3) with $b_v$ vanishing on $E$. Consequently $L(E^\perp)\subset E^\perp$, so $E^\perp\subset G$ and $N\subset E$. In particular $N\ne0$ precisely for a non-Gaussian state. This is a structural criterion given $\chi$, without a claim of finite-sample state identification.

## 3. Two compactness and invariance facts

**Compactness for a single input.** If Gaussian channels of fixed finite input and output sizes send one fixed normal state $\sigma$ to a trace-norm convergent sequence of states, their triples $(X,Y,l)$ are bounded. Indeed output characteristic functions converge uniformly, so have modulus at least $1/2$ on a common ball about zero, after omission of finitely many terms. This bounds $Y$ by (2) and bounds $X$ by decay of $\chi_\sigma$ at infinity. If $\|l\|$ diverged along a subsequence, take $z$ parallel to its representing vector with $l(z)=\pi$ and $z\to0$. The characteristic functions there would approach $-1$, a contradiction. At any cluster point (2) holds by closedness, and the limit channel gives the limiting state.

Conversely convergence of triples gives trace-norm convergence on any fixed normal input. For clarity, (2) gives pointwise convergence to the output of the limit channel. Matrix entries in any finite Fock block converge by Weyl inversion tested against the integrable polynomial-Gaussian transforms of the matrix units (equivalently, ordinary Fourier inversion of their Schwartz kernels). This finite-block step is related to the continuity argument in [PC-2572, §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/2622). Here the tail control comes from the normal limit itself. Choose a finite block projection $P$ with small tail in the limiting state. The other tails are then small too. The off-diagonal block of a positive trace-one matrix $\tau$ has trace norm at most $\sqrt{\operatorname{Tr}((I-P)\tau)}$ by factoring through $\sqrt\tau$. This proves the assertion.

**A fixing channel.** Let a square Gaussian channel $(X,Y,l)$ fix $\rho$. Apply compactness to its powers. In particular $X$ is power bounded and
$$
 \sum_{j=0}^{k-1}(X^j)^T Y X^j
$$
is bounded in $k$. The real label space splits as $E\oplus S$, the peripheral and stable spectral spaces. The unit-modulus part is semisimple and admits $k_i\to\infty$ with $X^{k_i}|_E\to I$ by simultaneous recurrence of finitely many phases. For $v\in E$, $Y[X^jv]\to0$ by summability. Recurrence gives $Yv=0$.

For any channel, positivity in (2) implies
$$
 \Omega_{\rm out}(v,w)=\Omega_{\rm in}(Xv,Xw)\quad
 (v\in\ker Y,\ w\text{ arbitrary}). \tag{5}
$$
Indeed a real vector of zero quadratic form belongs to the kernel of the whole positive Hermitian matrix. Iterate (5) for $v\in E,w\in S$. Boundedness on $E$ and decay on $S$ give $\Omega(E,S)=0$. Both spaces are symplectic and $X|_E$ is symplectic.

The restriction of the fixed state to $S$ is Gaussian by iterating (2): $X^kw\to0$ and the accumulated noise and displacement on $S$ converge by geometric decay with possible polynomial factors. For $v\in E,w\in S$, iteration gives
$$
 \chi(v+w)=\chi(X^kv+X^kw)e^{i l_k(v)} e^{i l_k(w)-Y_k[w]/2},
$$
where the subscript denotes the summed parameters of the power. The last factor tends to $\chi(w)$, and $\chi(X^kv)e^{i l_k(v)}=\chi(v)$. Uniform continuity on the bounded orbit proves factorization without dividing by $\chi(v)$. Thus $E$ is a carrier.

In fact $XN=N$. Within $E$, the least carrier is still $N$ since $N\subset E$ and one can append or remove the independent Gaussian factor on $S$. The affine symplectic action fixing the state on $E$ permutes its carriers (displacements split over either direct sum). It preserves the least one. By (5), $XG\subset G$. We have proved that any fixing channel splits on the **same** $N\oplus G$ into a Gaussian unitary preserving the state on $N$ and a Gaussian channel fixing the Gaussian state on $G$.

## 4. Exact and approximate recovery across a cut

Suppose Gaussian decoders $R_i$ on the output of $D$ satisfy $\|(R_iD)(\rho)-\rho\|_1\to0$. Apply compactness with input $D(\rho)$ to obtain a Gaussian decoder $R$ giving equality. For $RD$, the label matrix and added covariance are $X_D X_R$ and $Y_R+X_R^T Y_D X_R$. The latter vanishes on $N$, so $X_RN\subset\ker Y_D$. Section 3 gives $X_DX_RN=N$. This proves (1).

Conversely take a linear section $U:N\to\ker Y_D$ with $X_D Uv=v$. By (5), $U$ embeds $N$ symplectically. The marginal on $UN$ at the output of $D$ has exactly the desired characteristic function on $N$ up to a known displacement. Select these canonical modes by a symplectic change of basis, undo the displacement, discard the rest and append the specified Gaussian state on $G$. This is a Gaussian decoder of the target. It even restores every input on $N$ tensored with that Gaussian state. Thus failure of (1) forces a strictly positive distance from the whole Gaussian decoding family, with no decoder energy bound.

## 5. Test on the actual driven dynamics

Write $(X_t,Y_t,l_t)$ for the channel from the initial plant to the designated plant at time $t$, incorporating the prepared Gaussian controller and fields. It is obtained by solving the linear evolution and taking the plant output. Exact stabilization holds **if and only if** the triples are bounded for all sufficiently large times and every cluster triple as $t\to\infty$ has the following properties.

* $X$ preserves $N$ and $G$, $X|_N$ is symplectic, and $YN=0$.
* The affine action on $N$ is a symmetry of the known marginal, i.e. $\chi(v)=e^{i l(v)}\chi(Xv)$ there.
* On $G$ with Gaussian mean functional $a$ and covariance $V_G$, one has $a=a\circ X+l$ and $V_G=X^T V_G X+Y$ in restricted coordinates.

Necessity follows from §3. Sufficiency follows by factorization and trace convergence along convergent further subsequences. In particular this test separates the ability to store the state from whether the controller actually returns it. A conserved mode left in a memory, or rotated by an uncompensated phase, need not pass this test.

## 6. Why a noiseless subsystem is necessary throughout the evolution

Here is an explicit obstruction using the finite network **before** taking any large-time limit. Include all controller modes in the joint quadrature column $R(t)$ and write $P$ for injection of plant labels into joint labels, $Q$ for controller injection. Use the well-posed linear field equations after closing instantaneous loops:
$$
 dR=A(t)R\,dt+b(t)\,dt+B(t)\,dW(t),\qquad
 AJ+JA^T+BJ_f B^T=0. \tag{6}
$$
$J$ here is the joint commutator matrix. We take canonical field quadratures, including the inaccessible ports, and $J_f$ their commutator matrix. The second identity is preservation of the equal-time commutators, obtained by differentiating them including the field commutator term. Quadratic Hamiltonians and linear couplings give (6) by linearity of the Heisenberg equations. Bounded measurable coefficients on compact intervals suffice. Affine offsets are deterministic. Independent classical Gaussian drives, if used, can be represented by single quadratures of additional fields with the conjugates unused.

Let $F(t,s)$ solve $\partial_t F=A(t)F$, $F(s,s)=I$, and put $M(s)=F(s,0)$. This is invertible at finite times. Define the positive test matrix
$$
 K_\tau=\int_0^\tau P^T M(s)^{-1} B(s)B(s)^T M(s)^{-T}P\,ds. \tag{7}
$$
**Claim.** Even if $\rho_S(t_i)\to\rho$ only at a sequence $t_i\to\infty$, then
$$
 N\subset\bigcap_{\tau>0}\ker K_\tau. \tag{8}
$$
Consequently any violation at finite time implies $\liminf_{t\to\infty}\|\rho_S(t)-\rho\|_1>0$.

First suppose that the controller and field inputs are independent initially, with independent increments of the Gaussian fields of strictly positive covariance on the real quadratures. At a fixed cut $\tau$ all future evolution to the plant output is a Gaussian decoder of the joint modes. For the prefix channel to these joint modes the pullback of a label $w$ has plant label $P^TM(\tau)^Tw$, initial controller label $Q^TM(\tau)^Tw$, and field test $B(s)^TF(\tau,s)^Tw$ on $[0,\tau]$. Zero added variance is equivalent to vanishing of both latter labels by positivity of the Gaussian covariances. The first two label conditions for recovering $v$ force $w=M(\tau)^{-T}Pv$. The field condition is then $v\in\ker K_\tau$. Hence (1) is precisely the inclusion at that cut. Failure even gives a positive common error for all later times.

The necessity also holds with correlated Gaussian resources under the usual regular field interpretation: the resource state has finite variances on the actual linear combinations used at each finite time and on fixed compactly supported smooth field tests and controller quadratures. It may have correlations between times. Work on the untouched initial resources in the Heisenberg picture. For a sequence returning the state, pass to a cluster triple via §3. Fix $z\in N$. The resource part of the pulled-back plant observable at $t_i$ has variance $Y_{t_i}[z]\to0$. Its commutator with any fixed resource test of finite variance tends to zero by the uncertainty inequality. Taking the initial controller quadratures as tests gives $Q^TM(t_i)^TPz\to0$. The plant component tends to $Xz$, so
$$
 M(t_i)^TPz\longrightarrow P Xz.
$$
For $s\le\tau<t_i$ its field test is
$$
 B(s)^T M(s)^{-T} M(t_i)^T Pz
 \ \longrightarrow\ B(s)^TM(s)^{-T}P Xz
$$
in $L^2[0,\tau]$ by local boundedness. The limiting test pairs to zero under $J_f$ with all smooth compactly supported field tests there, hence vanishes. Since $XN=N$, (8) follows. No lower bound on the variance of all long field wave packets is being assumed.

**Meaning of (8).** Define $w_v(s)=M(s)^{-T}Pv$. For $v\in N$, $B(s)^Tw_v(s)=0$ almost everywhere simultaneously on a basis, and $\dot w_v=-A^Tw_v$. Thus
$$
 w_v(s)^TR(s)-\int_0^s w_v(u)^Tb(u)\,du=v^TP^T R(0).
$$
The same identity holds in Weyl form. These modes have exactly their initial commutators and commute with the other modes in their instantaneous symplectic complement. The derivative of $w_v^TJw_{v'}$ is $w_v^TBJ_fB^Tw_{v'}=0$ by (6). In a dilation, the output fields of each elapsed segment commute with the retained system at its end. Since the retained observables above reproduce the initial canonical modes, those modes cannot enter any discarded output (any such linear coefficient would have a nonzero commutator with some member of the canonical pairs). This is a dynamically noiseless subsystem, possibly in a moving frame.

The same lost-output argument applies to a causal linear dilation with delay memory when the retained memory includes the field in flight. For any fixed cut, each permanently discarded output test is a linear combination of initial plant and resource quadratures with finite resource variance. It commutes with every later designated plant output. In the returning subsequence and for $z\in N$, the resource commutator tends to zero as above. The discarded plant label must therefore commute with $Xz$ for all $z\in N$. In an invertible canonical dilation split at this cut into retained and discarded modes, the initial $N$ then has vanishing component in the discarded canonical summand by nondegeneracy. Here the field argument uses the canonical split and regular tests. Formula (7) itself is for the finite drift realization (6).

## 7. Consequences, checks and scope

* For constant $A,B$, (8) is equivalent to $B^T(A^T)^j PN=0$ for $0\le j<\dim R$ by analyticity and Cayley-Hamilton. This tests specific modes from the input state. The general linear decoherence-free subsystem criterion in the time-independent setting is discussed in [Yamamoto, (32)–(33)](https://arxiv.org/pdf/1406.6466).
* Let $PB_0$ be the fixed columns for independent, inaccessible plant ports. Their integrand in (7) is continuous at zero. Thus $B_0^T N=0$ is necessary. For vacuum Lindblad dilation this means $v^T R_S$ commutes with each port operator and its adjoint for $v\in N$, since these two commutators are the input noise coefficients up to an invertible quadrature change. If $\ker B_0^T$ is isotropic, no nonzero symplectic $N$ fits. In particular in a single mode any nonzero noise column suffices to exclude return. This argument does not replace inaccessible ports by fields that can be routed coherently back to the system.
* In a single mode with initial number state $|1\rangle$, the exposed state stays non-Gaussian at every finite time under pure loss. Yet by §4 no fixed nonzero loss permits even arbitrarily good deterministic Gaussian recovery. With position diffusion alone there is still one commuting noise-free quadrature, also insufficient. With two modes, take $|1\rangle$ on the first and vacuum on the second, leave the first stationary and apply pure loss only to the second. The plant stays exactly fixed. A blanket prohibition whenever any port is noisy would be false.
* A rotating noiseless subsystem need not give stabilization. Take two modes with the same input as in the preceding example. In a diagonal frame leave mode one alone and damp mode two. Rotate back by a passive mixing angle $\theta(t)$ with $\theta(0)=0$. This realizes (6) by changing the drift by the frame derivative and rotating the noise columns. The surviving excitation on mode one has probability $\cos^2\theta(t)$, and the two-mode trace error is $2|\sin\theta(t)|$. Both $\theta(t)=\sin t$ and $\theta(t)=t e^{-t}$ protect the moving modes exactly. Only the latter returns the state asymptotically. These are driven examples for the general test, with moving ports.

The conclusion concerns a **known** non-Gaussian state and unconditional trace norm. It includes arbitrary switching within the model, gains that grow in time, and mixed normal targets. The abstract decoder in §4 is a possibility test with unrestricted Gaussian channels. A specified network must pass §5 as well.

## 8. Relation to previous results

[Chatterjee and Andersen, §III, Theorems 1–3](https://arxiv.org/pdf/2510.20971) use fixed-point iteration for no-broadcasting. [Girotti and Poletti, Theorems 11 and 13](https://arxiv.org/pdf/2412.10020) obtain a Gaussian stable factor and Hamiltonian modes for continuous homogeneous Gaussian Markov semigroups with a normal invariant state. [Shirokov, Corollary 4](https://arxiv.org/pdf/1212.2354) distinguishes isotropic and symplectic possibilities in the noise kernel for channel reversibility on families. [Mele et al., Theorem 2 and Definition 3](https://arxiv.org/pdf/2504.19319) discuss pure-state compression and a convex-roof mixed-state quantity. The subspace in §2 uses an actual product decomposition of the specified density operator.

Here the single-state decoder criterion, including closure in trace norm, follows from a common least symplectic carrier and the discrete fixing-channel argument. It yields an obstruction on every finite prefix of a driven evolution. No use is made of an inference that Gaussianity of an environment marginal alone would guarantee recoverability. The separate network problem [PC-359, submission 78](https://github.com/OpenRSI-Foundation/physics-commons/issues/78) concerns active correction and uniform port models. Our criterion depends on the prepared state and applies also to rank-deficient noise.
