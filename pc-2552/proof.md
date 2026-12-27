# A post-caustic obstruction to uniform decay of the conditional Bohmian quantum force

Denis Titov · Independent researcher · assisted by OpenAI Codex

[PC-2552](https://openrsi.foundation/openrsi-physics/commons/p/PC-002552/) · A negative result for fixed Schrödinger environments.

## 1. Claim and quantifiers

We take the uniformity in [Allori, Dürr, Goldstein and Zanghì, §9, remarks 1–4](https://arxiv.org/pdf/quant-ph/0112005) literally. The environment, including its initial state and coupling, is fixed **before** the initial particle wave is varied. The kinetic energy determining the wavelength is the initial mean kinetic energy of the particle. The observation time is fixed in the macroscopic units of their (29)–(30). All probabilities below are joint Born probabilities. By equivariance they describe the reading at the actual configuration whenever the Bohmian flow is defined.

We use the conditional wave in the question. At a given time take the modulus $R(x,y)=|\Psi(x,y)|$ and evaluate
$$
 D=\frac{L}{2v^2}\nabla_x\left(\frac{\Delta_x R}{R}\right)(X,Y).
 \tag{1}
$$
Here and below $\hbar=m=1$, $h=2\pi$, $v^2=\|\nabla\psi_0\|_2^2$, $\lambda=2\pi/v$, $\epsilon=\lambda/L$, $T=L/v$. An $x$-independent normalization of a conditional wave cancels. Equation (1) is the spatial quantum force of that wave in the prescribed units. For entangled states, environment derivatives in the joint quantum potential or time derivatives of the conditional wave can enter a different question about total acceleration. Section 8 treats that observable separately.

**Theorem.** In the fixed scalar Schrödinger setting below, there is no interaction giving the proposed uniform convergence. One smooth bounded, nonquadratic external potential suffices. With the extra differentiability in §8 the obstruction holds also for the joint quantum force and the full acceleration deviation. There are two initially disjoint smooth packets and a fixed complex ratio $z$ such that, for $P=2^j$ and $\epsilon_j\asymp 2^{-j}$, at $t=T_j$,
$$
 \Pr\left\{|D|>\frac{1}{\epsilon_j j^4}\right\}\longrightarrow 1.
 \tag{2}
$$
In fact for each fixed environment almost every $z$ in a specified annulus works. There is also a fixed interval about $t/T_j=1$ on which, for almost every fixed scaled time, the liminf of this probability is positive. The isolated classical rays have passed a caustic on the occupied part of both packets. There is therefore no uniform decay rate. The lower scale in (2) exceeds $\epsilon_j^{-\alpha}$ eventually for every $\alpha<1$. No optimality of the factor $j^4$ is claimed.

### The Hamiltonians covered

Let $x\in\mathbb R^d$, $d\ge2$ (in particular $d=3$), and $y\in\mathbb R^b$ describe any finite number of environment coordinates. Take a fixed normalized bath wave $\chi$ and product initial data $\psi_0(x)\chi(y)$. Let
$$
 H=-\tfrac12\Delta_x+K_y+U(x,y),\qquad
 K_y=-\sum_{\ell=1}^b a_\ell\partial_{y_\ell}^2,\quad a_\ell>0 ,
 \tag{3}
$$
be self-adjoint, with real scalar potential including $V$, the bath potential and the interaction. This is the structure of [the original paper, (1)–(4)](https://arxiv.org/pdf/quant-ph/0112005). Arbitrary fixed strengths are allowed. The theorem applies under **either** of the following precise domain conventions.

* **S (strong solutions).** Every $f\chi$ for $f\in C_c^\infty(\mathbb R^d)$ belongs to $D(H)$. The differential expression acts in distributions, with $Uu$ locally integrable for $u\in D(H)$. It suffices that this holds on a full-measure open set, for instance off collision sets. No lower spectral bound is needed.
* **F (finite form energy).** $H$ is given by the lower-bounded closed quadratic form with the kinetic terms in (3) and the ordinary potential integral. The form domain is contained in $H^1\cap L^2(|U|\,dx\,dy)$ and contains every $f\chi$ as above. This includes the usual finite-energy preparations in standard form sums.

In S the ordinary local differential action implies
$$
 H(f\chi)=-\tfrac12(\Delta f)\chi+ f h_0(x,y),\qquad
 h_0\in L^2(K\times\mathbb R^b)\ \text{for each compact }K\subset\mathbb R^d.
 \tag{4}
$$
Indeed apply $H$ to a cutoff equal to one near $K$ times $\chi$ and use the product rule there. Outside the support use locality. Equalities on the full-measure open set suffice. In F, $\chi\in H^1$ and $\int_{K\times\mathbb R^b}|U|\,|\chi|^2<\infty$ by the same cutoff test. Neither assumption demands regularity of the third derivatives uniformly in the incoming speed.

As in the question, the force is required to be defined. We use the spatial jets through order three of the two evolved waves at almost every nonzero point where both are sampled. Classical smoothness off nodes suffices, as do almost-everywhere jets with the usual sum, product and chain rules and first derivatives agreeing with the weak derivatives. For the interval statement take jointly measurable versions. Values assigned at nodes of a sampled wave make no difference. Section 7 gives a further version for rough bath preparations.

The result concerns the uniform claim for the fixed Hamiltonian model. It does not prohibit classical behavior for a restricted class of incoming waves, or address a different model that changes the coupling, the bath or a measurement schedule with $\epsilon$. Conditions S and F are explicit. Self-adjointness alone for an arbitrary abstract operator would not imply the local or preparation conditions used here.

## 2. Incoming waves and the isolated caustic

Take $e_1$ along the first coordinate. Let $b_0$ be a nonnegative smooth product bump, even in each coordinate, normalized in $L^2$, supported in $(-1/8,1/8)^d$ and positive near zero. Set
$$
 c^2=1+4\int x_2^2 b_0(x)^2\,dx,\quad C_0=\|\nabla b_0\|_2^2,\quad
 V(x)=\cos(x_1/c).
$$
Then $L=(\|\nabla V\|_\infty/\|\nabla^3 V\|_\infty)^{1/2}=c$ by the sup convention of (19) in the source. Write
$$
 f_\sigma^P(x)=b_0(x+\sigma e_1)
          \exp\{iP(\sigma x_1-x_2^2)\},\qquad \sigma=\pm1 ,
 \qquad \psi_0=\frac{f_+^P+z f_-^P}{\sqrt{1+|z|^2}},
 \qquad 1/8\le |z|\le1/4 .                                    \tag{5}
$$
The two supports are disjoint. Both kinetic readings equal $v^2=P^2c^2+C_0$, so all the choices of $z$ have exactly the same clock. At $t=\tau T$, the scaled free-flight parameter $s=Pt=\tau Pc/v$ tends to $\tau$. This uses **fixed** $\hbar$, mass and potential. It is one of the limits included by uniformity in the wavelength.

For the isolated classical motion with velocity given by the initial phase gradient, the second coordinate is $x_2(t)=(1-2Pt)x_2(0)$, since the force of $V$ has no transverse component. Thus there is a caustic at $s=1/2$ with nonzero initial density. On each occupied branch the derivative of the first coordinate with respect to its initial position is $1+O(t^2)$ by the bounded Hessian of $V$ and zero longitudinal initial velocity derivative. All other coordinate derivatives are unchanged. The longitudinal centers meet up to $O(P^{-2})$ at $s=1$. The phase can be smoothly interpolated across the empty region between the packets. No caustic formed by that interpolation is used.

## 3. A free comparison through the focus

Let $B_\sigma(t)=e^{it\Delta_x/2} f_\sigma^P$. On $0\le s\le 5/4$ the following elementary free estimates hold with constants independent of $P\ge1$.

1. For $s\ne1/2$, $\|B_\sigma(t)\|_\infty\le C|1-2s|^{-1/2}$. The right side is **integrable in $s$**.
2. Choose a fixed smooth compact cutoff $\eta$ equal to one on a sufficiently large neighborhood of all the transported supports $x_0+s(\sigma e_1-2x_{0,2} e_2)$ in this interval, for $x_0$ in the initial supports. Outside this neighborhood on the cutoff transition the wave and its first two derivatives are $O(P^{-N})$ for every $N$.
3. On any compact interval about $s=1$ avoiding the focus the leading waves are
$$
 \begin{split}
 A_\sigma(s,x)&=|1-2s|^{-1/2}
 b_0\big(x_1+\sigma(1-s),x_2/(1-2s),x_3,\ldots,x_d\big),\\
 \Phi_\sigma(s,x)&=\sigma x_1-s/2-x_2^2/(1-2s).
 \end{split}                                                        \tag{6}
$$
There is a common unit-modulus factor $\gamma$ such that $\eta B_\sigma$ differs from $\gamma A_\sigma e^{iP\Phi_\sigma}$ by $O(P^{-1})$ in $L^2$ and in the norm of $P^{-1}\nabla_x$ in $L^2$, uniformly there.

For verification, in coordinate 1 use the exact free translation with velocity $\sigma P$ and phase $P(\sigma x_1-s/2)$. In coordinate 2 complete the square in the free kernel. For a factor $b_2$ of the bump the result, up to the common Fresnel phase, is
$$
 |a|^{-1/2} e^{-iP x_2^2/a}\,
       (e^{i(t/a)\partial_2^2/2} b_2)(x_2/a),\quad a=1-2s.
$$
The Fourier $L^1$ norm of a smooth bump bounds the evolved factor for every real time. Away from $a=0$ replacing the free envelopes by their initial data has error $O(1/P)$ in each fixed Sobolev norm by the Fourier multiplier bound $|e^{i\theta}-1|\le|\theta|$. After cutoff the phase gradients divided by $P$ are bounded. This proves 1 and 3. For 2 the full kernel phase in the integration variable $r$ is
$P(|x-r|^2/(2s)+\sigma r_1-r_2^2)$. Its gradient has magnitude at least a fixed multiple of $P/s$ on the transition. Repeated integration by parts gains $s/P$ per step, absorbing the kernel prefactor and any fixed number of derivatives, even as $s\downarrow0$. At $s=0$ use the initial support. In particular the focus causes no loss in the cutoff commutator.

## 4. Passage through an arbitrary fixed interaction in S or F

Write $u_\sigma=e^{-itH}(f_\sigma^P\chi)$, $w_\sigma=\eta B_\sigma\chi$ with $0\le\eta\le1$, and $e=u_\sigma-w_\sigma$, suppressing the sign in estimates. At the observation times near $s=1$ we claim
$$
 \|e\|_2=o(1),\qquad P^{-1}\nabla_x e\longrightarrow0
       \quad\text{locally in measure}.                             \tag{7}
$$
The first conclusion will hold throughout the flight. The argument never propagates a third derivative estimate.

### S

The path $w$ is continuous in the graph norm for fixed $P$ by (4), and differentiable in $L^2$. Its residual is
$$
 (H-i\partial_t)w=[-\Delta_x/2,\eta] B_\sigma\chi+\eta B_\sigma h_0 .
$$
By §3 its norm is bounded a.e. by $C_N P^{-N}+C|1-2s|^{-1/2}$. Unitarity and integration of the residual with $dt=ds/P$ give $\sup_{0\le s\le5/4}\|e\|_2=O(P^{-1})$. At observation $\|He\|_2=O(P^2)$ by (4), the free $H^2$ bound for $B_\sigma$, and conservation of $\|Hu\|_2$.

Let $\mathcal L=\tfrac12\Delta_x-K_y$, the constant elliptic operator with positive coefficients of the pure second derivatives. On a compact set inside the regular region the graph norm of $H$ controls $\|Ue\|_{L^1}$ there. Indeed multiplication into this local $L^1$ space is everywhere defined on $D(H)$ with closed graph, by taking almost-everywhere convergent subsequences. Hence $\mathcal L e=Ue-He$ is locally $O(P^2)$ in $L^1$.

Here is the local estimate needed in place of an energy bound. On nested compact neighborhoods $K\subset\mathrm{int}(K')$ in the regular region,
$$
 \int_{K\cap\{|e|<\rho\}}|\nabla e|^2
 \le C_{K,K'}\rho\big(\|e\|_{L^1(K')}+\|\mathcal L e\|_{L^1(K')}\big).
 \tag{8}
$$
For smooth $e$, apply $\mathcal L$ to $F(e)=(\rho^2+|e|^2)^{1/2}-\rho$, viewing the argument as a real pair. Its first derivative has norm at most one. Its Hessian is nonnegative, and is at least $(2\sqrt2\,\rho)^{-1}I$ for $|e|<\rho$. Multiply by a nonnegative smooth cutoff equal to one on $K$ and supported inside $K'$. Move $\mathcal L$ onto the cutoff in the integral of $\mathcal L F$ and use $F\le |e|$. This gives (8) by ellipticity. For the distributional case, $e$ has a locally integrable weak gradient. Locally subtract the fundamental solution convolved with a compactly supported localization of $\mathcal L e$. The remainder is harmonic for $\mathcal L$ and the gradient of the kernel is locally integrable by linear rescaling of the Laplacian. Mollify on the interior, then use a subsequence with a.e. convergence of values and gradients and Fatou on $|e|<\rho$.

The measure in $K$ where $|\nabla e|/P>h$ is thus at most $C(P^{-2}\rho^{-2}+\rho/h^2)$. Take $\rho=P^{-2/3}$ and any fixed $h>0$. Exhaustion of the full-measure region proves (7).

### F

Write $q$ for the form, with first argument conjugate linear. After adding a sufficiently large multiple of the squared norm the form norm controls the $H^1$ and weighted $L^2(|U|)$ norms, by the closed graph theorem applied to the two inclusions. By conservation the form norm of $u$ is $O(P)$ throughout, since its initial potential integral is bounded by the compact product test in §1. The test $w$ is differentiable in the form domain for fixed $P$, by the same integrability and its smooth compact particle factor.

Differentiate $\langle w,u\rangle$ in the weak equation. The free particle part cancels the time derivative on $w$ up to the cutoff commutator in §3. This identity follows also by spectral truncation of the initial vector and convergence in the form norm. We bound the remaining terms after time integration.

* In the bath kinetic pairing approximate $\chi$ in $H^1$ by a smooth compact $\chi_0$, in this pairing alone. The integrated error is at most $C\|\chi-\chi_0\|_{H^1}$ by $\|\nabla_y u\|_2=O(P)$ and the length $O(P^{-1})$. Move both derivatives onto $\chi_0$ for a remaining cost $O_{\chi_0}(P^{-1})$.
* For $|U|\le M$ the integrated potential cost is $O(M/P)$. For the tail apply Cauchy–Schwarz with weight $|U|$. The $u$ factor is $O(P)$ and the $w$ factor is bounded by
$$
 C|1-2s|^{-1/2}
 \left(\int_{\{\eta\ne0,\ |U|>M\}}|U|\,|\chi(y)|^2\,dx\,dy\right)^{1/2}.
$$
The integral in parentheses tends to zero. The singular prefactor integrates to $O(1/P)$ in physical time.

Taking $P$ large for fixed approximant and cutoff, then removing both, gives $\langle w,u\rangle=1+o(1)$ uniformly. Since $\|w\|\le1$, the first part of (7) follows.

At observation $q(u,u)=v^2/2+O(1)$ and $q(w,w)=v^2/2+o(P^2)$. For the latter use (6), $\int|\nabla\Phi_\sigma|^2 A_\sigma^2=c^2$, and the bounded weighted and bath kinetic norms of $w$ away from the focus. Here $A_\sigma$ is real. The form norm of $e$ is $O(P)$. In $q(w,e)$ move the particle Laplacian to $w$ for a bound $O(P^2)\|e\|_2=o(P^2)$. The bath and potential terms are $O(P)$ by Cauchy–Schwarz. Expansion of $q(w+e,w+e)$ now gives $q(e,e)=o(P^2)$, hence $\|\nabla_x e\|_2=o(P)$. This proves (7) under F as well.


## 5. An amplitude test insensitive to the uncontrolled higher derivatives

At a nonzero point of a scalar wave $h$ use the particle derivatives
$$
 w_h=\frac{\nabla h}{Ph},\qquad M_h=\frac{\nabla^2 h}{P^2 h},\qquad
 \ell_h=\operatorname{tr} M_h,\qquad J_h=\frac{\nabla\Delta h}{P^3 h}.
$$
Here $w_h$ denotes a vector of logarithmic derivatives, distinct from the comparison wave of §4. Since $\Delta|h|/|h|=\Re(\Delta h/h)+|\Im(\nabla h/h)|^2$, differentiation gives
$$
 G_h=P^{-3}\nabla(\Delta|h|/|h|)
 =\Re(J_h-\ell_h w_h)+2\Im(M_h)\Im w_h
                 -2\Im(w_h w_h^{\mathsf T})\Im w_h .              \tag{9}
$$
The transpose is ordinary, with no complex conjugation. In particular $\epsilon |D|=\pi(P/v)^3|G_h|$.

Put $f=u_+$ and $g=u_-$ at the observation time. Use normalized area measure for $z$ in the annulus in (5), only as a selection device. At points with $fg\ne0$ define
$$
 q_0=g/f,\qquad \xi=\frac{zq_0}{1+zq_0},\qquad B=w_g-w_f.
$$
For $h=f+zg$, every displayed normalized jet before (9) interpolates affinely, for instance $w_h=w_f+\xi B$. Thus (9) is a real vector polynomial of degree at most three in the two real coordinates of $\xi$. Its homogeneous cubic part is exactly
$$
 -2\Im\big((\xi B)(\xi B)^{\mathsf T}\big)\Im(\xi B).              \tag{10}
$$
No second or third derivative occurs in (10).

**Pointwise estimate.** Wherever $1/2\le |q_0|\le2$ and $|B|\ge b_*>0$,
$$
 \Pr_z\{|G_{f+zg}|\le r\}\le C b_*^{-1}r^{1/3}\quad (r>0).           \tag{11}
$$
Indeed choose a complex unit $\omega$ so $X=\Re(\omega B)$ and $Y=\Im(\omega B)$ have equal length. A quarter-turn interchanges the lengths. The projection of (10) at $\omega$ onto $X/|X|$ has absolute value
$2(|X||Y|^2+(X\cdot Y)^2/|X|)\ge |B|^3/\sqrt2$.
On every real line parallel to $\omega$ the projected polynomial is therefore cubic with this leading coefficient in absolute value. If its modulus is at most $r$, some one of its three complex roots lies within $(\sqrt2 r)^{1/3}/b_*$ of the line parameter, by factoring the polynomial. The total length of the sublevel set along the line is at most six times this radius.

Here $|zq_0|\le 1/2$, so $|\xi|\le1$. Integrating across the disk costs a transverse length at most two. Under the inverse change of variable the area factor is $|1+zq_0|^4/|q_0|^2\le81/4$. Divide by the annulus area $3\pi/64$. This proves (11), with constants independent even of arbitrarily large lower-degree coefficients. The Born density for the superposition is
$$
 p_z=\frac{|f+zg|^2}{1+|z|^2},\qquad
 \frac{4}{17}|f|^2\le p_z\le\frac94|f|^2                           \tag{12}
$$
on the same region. Disjointness at preparation and unitarity ensure global normalization.

## 6. A single pair of input weights and a probability limit

At $\tau=1$, (6)–(7) give $|f|,|g|\to |b_0\chi|$ in $L^2$, using evenness in coordinate 2. On bounded subsets where this limit is bounded away from zero and finite, demodulating each wave by its own unit phase gives convergence in measure of the wave to $b_0\chi$ and of its scaled derivative, multiplied by the same unit factor, to $i\nabla\Phi_\sigma(1,x)b_0\chi$. In particular $B\to-2i e_1$ in measure there. The set
$$
 E_j=\{fg\ne0,\quad 1/2\le|g/f|\le2,\quad |B|\ge1\}
$$
therefore carries $1-o(1)$ of both $|f|^2$ and $|g|^2$. To see this first restrict to bounded sets where $1/n\le |b_0\chi|\le n$, use $L^1$ convergence of the squared moduli and then exhaust in $n$. Since $p_z\le |f|^2+|g|^2$, the missing probability is $o(1)$ uniformly in $z$.

Set $P=2^j$ and $r_j=(v/P)^3/(\pi j^4)$. By (9), (11) and (12),
$$
 \mathbb E_z\int_{E_j} {\bf1}_{\{|D|\le1/(\epsilon_j j^4)\}}p_z\,dx\,dy
 \le C'j^{-4/3}.                                                  \tag{13}
$$
The series converges. By Tonelli the good-set integral tends to zero for almost every **fixed** $z$. Only this integral was summed. The probability outside $E_j$ need not be summable. This proves (2).

For $\tau$ in a sufficiently small fixed closed interval about 1 the two limiting envelopes in (6) are both bounded below on a common small ball about $x=0$, with ratio strictly between $3/4$ and $5/4$ there. Use also a bounded positive-measure set where $|\chi|$ is bounded above and bounded away from zero. On this product patch the same argument gives $\liminf_j\int_{E_j}|f|^2\ge c_1>0$ for each such $\tau$, with the same $c_1$ by the common lower bound. Equation (13) holds at each $\tau$. Integrating in $\tau$ and applying Tonelli gives, for almost every fixed $z$ and almost every such fixed $\tau$, a lower limit of at least $4c_1/17$ for the exceedance probability. Intersect with the full-measure choice at $\tau=1$. No averaging over a random preparation or a random time enters (2).

There is also a worst-input statement without the logarithmic loss. Use a small constant $r$ in (11) at $\tau=1$. For all sufficiently large $P$ the mean over $z$ of the probability of $|G|>r$ exceeds $1/2$. Some $z$ then gives at least this probability at a threshold $c_2/\epsilon$, $c_2>0$ independent of $P$. That choice may vary with $P$.


## 7. A weaker obstruction even for rough initial bath waves

The following alternative does not require $\chi$ itself to have finite form energy. Assume (3) has a dense set of bath vectors satisfying the product test (4) with strong domain membership. It suffices for this that all smooth compact products belong to the differential operator domain with $U$ locally square integrable. For the actual fixed normalized $\chi$, assume that for each $p\in H^1(\mathbb R^d)$,
$$
 \sup_{0\le t\le t_0}
 \|\nabla_x e^{-itH}(p\chi)\|_2<\infty                               \tag{14}
$$
for some common $t_0>0$. The same convention on the force jets applies. Then for almost every fixed $z$ the probability in (2) has **strictly positive liminf**. Thus even here convergence in probability to zero fails.

Indeed $L^2$ comparison with $\eta B_\sigma\chi$ follows from the residual estimate on a dense set by unitarity and $\|\eta B_\sigma\|\le1$. The error from changing the bath vector in both terms is at most twice the norm of the change. The maps in (14) into $L^2$ are closed on $H^1$ by closedness of weak differentiation and unitarity. By the closed graph and uniform boundedness theorems their operator norms are uniformly bounded. Hence at observation $\|\nabla_x f\|_2+\|\nabla_x g\|_2=O(P)$.

At $\tau=1$ set $F=\bar\gamma e^{-iP\Phi_+}f$ and $J=\bar\gamma e^{-iP\Phi_-}g$, using the actual $s$ in (6). Both converge strongly in $L^2$ to $B_0=b_0\chi$. Their $P^{-1}$-scaled particle gradients are locally bounded in $L^2$ and converge weakly there to zero by distributional testing. Consequently
$$
 W_P=\bar\gamma^2 e^{-iP(\Phi_++\Phi_-)}
               \frac{f\nabla_x g-g\nabla_x f}{P}
 =F\frac{\nabla_x J}{P}-J\frac{\nabla_x F}{P}-2i e_1 FJ
 \ \rightharpoonup\ -2i e_1 B_0^2
$$
against every bounded compactly supported test, by strong times weak convergence. Choose a bounded patch where $0<c\le|B_0|\le C$ of positive measure and test the first component with $i\overline{B_0^2}/|B_0|^2$ there. Deleting points outside $1/2\le|g/f|\le2$ or with $fg=0$ costs $o(1)$ in this integral. Their measure in the patch tends to zero and Cauchy–Schwarz bounds the loss by a constant times the $L^2$ norms of $f,g$ on the deleted set, which vanish.

On the remaining set $S_P$, $|W_P|=|fg|\,|B|$, so for large $P$
$$
 \int_{S_P}|f|^2 |B|\ge c'>0,\qquad
 \int_{S_P}|f|^2 |B|^2\le C'
$$
using (14) and comparability in the second bound. Restrict to $|B|\ge c'/2$. The first integral loses at most $c'/2$ and Cauchy–Schwarz gives $|f|^2$-mass at least $(c')^2/(4C')$. Use (11)–(13) with $b_*=c'/2$ and this smaller good set. Its mass is bounded below uniformly, which proves the assertion.

For example a bounded real potential with bounded particle gradient satisfies (14) for every normalized bath vector. Multiplication is bounded on the space with norm $\|u\|_2+\|\nabla_x u\|_2$ and the free group preserves that norm. Iterating the bounded perturbation integral equation on that space gives the bound by the exponential series. For this example the same equation even gives an $O(t)$ error in the scaled particle norm $\|u\|_2+P^{-1}\|\nabla_x u\|_2$ for the packets, compared with their joint free evolution. Strong continuity of the free bath motion then gives (7).

## 8. Alternate observable including the bath part of the acceleration

There is a potential ambiguity about the force once the wave is entangled. Under S or F we can also treat the full particle acceleration. Assume here that the joint derivatives required below exist with the same calculus conventions. Define
$$
 \nabla_*=(\nabla_x,\sqrt{2a_1}\partial_{y_1},\ldots,\sqrt{2a_b}\partial_{y_b}),
 \qquad \Delta_*=\nabla_*\cdot\nabla_*,
 \qquad D_*=\frac{L}{2v^2}\nabla_x\left(\frac{\Delta_*R}{R}\right).
$$
Both (2) and the interval conclusion hold with $D_*$, also after adding any measurable vector field independent of $z$ at the sampled configuration. In particular the field $-(L/v^2)\nabla_x(U-V)$ is allowed when defined. Where the ordinary Bohmian acceleration law holds, this last sum measures deviation of the actual acceleration from the external classical force alone, in the same units. Indeed, locally writing $\Psi=R e^{iS}$, the real Schrödinger equation gives
$$
 \partial_t S+\tfrac12|\nabla_* S|^2+U-\tfrac12\Delta_*R/R=0 .
$$
Taking the particle gradient along velocities $\nabla_x S$ and $2a_\ell\partial_{y_\ell}S$ gives the assertion. This interpretation needs the corresponding time and spatial differentiability and existence of the flow. The fixed-time probability estimate only uses spatial jets.

To prove the estimate, replace all input derivatives in (9) by $\nabla_*$ derivatives and keep the particle components of the output. Addition of the vector field affects only the constant term after rescaling to $G$. In S, (8) already controls **all** scaled derivatives of the error in measure. In F this follows from the full form norm estimate. The comparison wave has vanishing scaled bath derivative in measure at observation. For F this follows directly from $\chi\in H^1$. For S, on every interior regular patch the local fundamental solution argument in §4 applied to a product with particle cutoff equal to one gives locally integrable bath derivatives there. Multiply by $\eta B_\sigma/P$, uniformly $O(P^{-1})$ near observation. Thus on the overlap patches the joint difference of scaled logarithmic gradients tends in measure to $(-2i e_1,0)$, including at each fixed $\tau$ of §6.

Along the fixed complex direction $\omega=(1+i)/\sqrt2$ the first particle component of the cubic (10) at that limit is $-8\sqrt2$. On a fixed neighborhood of the limit it has magnitude at least one, by continuity. Intersect the good sets with this neighborhood condition. Their limiting mass bounds persist. Slicing as in (11) and using (13) proves both assertions. One can take the same full-measure set of $z$ for any fixed finite list of these observables by intersecting the sets obtained separately. For the last claim about classical acceleration this includes the conditional force, the joint quantum force and the full deviation. No joint derivative estimate is asserted under (14) alone.


## 9. Scope and comparison

The counterexample uses two fast packets. In particular the initial longitudinal momentum, divided by $P$, lies near $+1$ or $-1$ with probability tending to one, by translating the Fourier transform of the first bump factor. It does not rely on a vanishing fraction with very high kinetic energy. The time $T$ shrinks in ordinary units, while the flight distance and the observation time in the prescribed units stay of order one. There is no wait of a fixed laboratory duration for the environment to make a record of the branch. Requiring such a wait, restricting the velocities, or accelerating the bath with the incoming particle would change the quantifiers.

* [Allori, Dürr, Goldstein and Zanghì](https://arxiv.org/abs/quant-ph/0112005), §§7–9, discuss interference on return and environmental selection before the first caustic. The present example tests their arbitrary-sequence uniformity with the conditional wave specified in PC-2552. The initial product preparation is a permissible unentangled preparation. The evolved state is never assumed to remain a product.
* [Figalli, Klein, Markowich and Sparber](https://arxiv.org/abs/1202.3134) analyze WKB Bohmian dynamics and multivalued regimes in the isolated problem. [Dürr and Römer](https://arxiv.org/abs/1003.5159) treat semiclassical wave packets. [Contopoulos and Tzemos](https://arxiv.org/abs/2411.12472) study examples of trajectories. A conclusion about trajectories for selected initial states or an isolated multiphase limit does not by itself control the third spatial derivatives of the conditional modulus after coupling.
* [Romano](https://link.springer.com/article/10.1007/s10701-023-00679-w) discusses the classical limit via decoherence and selected effective wave packets. Here the point is whether environmental selection can happen in time **uniformly**. The estimates through the focus and the cubic test give a quantitative obstruction without assuming that such selection occurs.

The conclusion is negative for every fixed environment in the stated classes. The catalogue does not specify the full universe of admissible couplings. No exclusion is claimed for a singular realization outside all three domain alternatives, a nonlocal or momentum-dependent coupling, infinitely many bath coordinates outside this model, an initially engineered record that depends on the input, or a family of environments retuned along the limit. A lower bound on an instantaneous spatial quantum force also does not by itself prove a lower bound on the deviation of an entire trajectory.

