# Net work of universal quantum channel simulation under energy conservation

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-1727](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1727) · [Background, sources and tests](README.md)

## 1. Answer, accounting and example

The proposed universal rate can be **strictly too low**, even with arbitrarily large coherent resources returned for free-energy credit. I give a single-letter rate for the following explicit net-work convention, including an energy-conserving construction. The converse is also a necessary bound on any stricter budget that covers the same physical resource losses.

Write $\Phi:A\to B$ for a finite-dimensional channel, $V:A\to B\otimes E$ for a Stinespring isometry and $\Psi$ for its complementary channel to $E$. All logarithms are natural, $\beta>0$, and $F_H(\rho)=\operatorname{Tr}H\rho-S(\rho)/\beta$. Put
$$
 D=\Phi^*(H')-H,\qquad d(\rho)=\operatorname{Tr} D\rho,\qquad
 g(\sigma)=S(\sigma)-S(\Phi\sigma).
$$
The capacity in the question is $C=\max_\rho[d(\rho)+g(\rho)/\beta]$.

**Convention.** Each block uses finite systems, with arbitrary growth of their sizes, gaps and degeneracies. A Gibbs bath $L$ at inverse temperature $\beta$ and all independent resources $R$ start in $\gamma_L\otimes\xi_R$, in product with the signal and any external reference. All batteries, clocks, catalysts and nonthermal ancillas are in $R$, including any correlations among them. The global unitary conserves total energy. A change of signal Hamiltonian uses two sectors of a single carrier with the direct-sum Hamiltonian. The input is in the $A^n$ sector and the output in the $B^n$ sector, with additive Hamiltonians on these sectors. Equivalently include a switch with its energy in the balance. The bath and resources have the same physical carriers initially and finally. A port supplied by consuming a separate blank must also be accounted for.

For input $\rho_n$ the work debit is
$$
 W_n(\rho_n)=F_{H_R}(\xi)-F_{H_R}(\xi'_{\rho_n}),
 \qquad w_n=\sup_{\rho_n} W_n(\rho_n)/n .
$$
Here $\xi'_{\rho_n}$ is the final unconditional marginal. This credits the entire joint returned resource and debits its energy loss or entropy increase, even if its trace distance from the initial resource is small. The construction also works if only the sum of the returned marginal free energies of the individual initially independent devices is credited. There is no credit for correlations with the signal or bath. This measures worst-input **net** work. It does not bound the up-front investment, guarantee a deterministic energy shift on every branch, or assume access to the input in choosing the protocol. A limit on initial resource size or a deterministic battery requirement may further restrict the achievable rates. For a fixed Hamiltonian there is no switching convention to choose.

**Theorem 1.** The infimum of $\limsup w_n$ over such simulations with full diamond error $\delta_n=\|\widetilde\Phi_n-\Phi^{\otimes n}\|_\diamond\to0$ is
$$
 \boxed{R_*=\max_{\rho,\sigma:\ \Psi\rho=\Psi\sigma}
       \left[d(\rho)+\frac{g(\sigma)}{\beta}\right].} \tag{1}
$$
In fact every such simulation has $\liminf w_n\ge R_*$. Different Stinespring choices give the same equality constraint, since each factors through a minimal dilation by an isometry on the environment. The capacity is attainable in this model exactly when the two-state maximum equals the one-state maximum. Section 6 gives explicit coherence requirements in quantum Fisher information (QFI). In particular the entire worst-case overhead cannot always be removed by increasing the QFI.

### A strict qubit example

The measurement example is known in studies of coherence costs, including [Tajima and Takagi](https://arxiv.org/abs/2404.03479) and the [one-shot treatment by Zhang](https://yuxuanzhang1995.github.io/agentic-research/gibbs-channel-costs/). The assertion here concerns the asymptotic **net work** even when an explicit coherent source is allowed.

Let $H=\Delta|1\rangle\langle1|$, $\Delta>0$, measure in the $X$ basis and record the outcome in a classical bit. Take $H'=cI$ with
$$
 c=\beta^{-1}\log\!\frac{2}{1+\exp(-\beta\Delta)} .
$$
The two partition functions agree. Both output and complement can be chosen to be the outcome distribution, by copying the measurement label into both ports. The channel maps the Gibbs state to the Gibbs state. It fails time covariance, since free precession can change the measured probabilities. Relative entropy contraction gives $C=0$, attained on the Gibbs state.

The orthogonal-basis measurement has $g\le0$ by pinching. Also $d\le c$. The pair $\rho=|0\rangle\langle0|,\ \sigma=I/2$ has the same environment, $d(\rho)=c$ and $g(\sigma)=0$. Thus $R_*=c>0$. At $\beta\Delta=\log 3$ the excess is $\log(3/2)/\beta$ per use.

**Even with $H'=H$** and the same measurement in the $X$ basis followed by recording in the $Z$ basis, $D=\Delta(Z-X)/2$. For any $\rho$ choose $\sigma$ its $X$-pinching. The complements agree and $g(\sigma)=0$, hence $R_*=\Delta/\sqrt2$. For $C$ to equal this, the same state would have to maximize $D$ and be diagonal in the $X$ basis. The top eigenvector is unique and does not have that property. Compactness gives a strict gap. This second separation needs no change of Hamiltonian or dimension.


An explicit estimate is useful. In Bloch coordinates $(x,y,z)$, $g$ is minus the relative entropy to the $X$-pinching. Measuring $Z$ on both arguments gives $g\le -z^2/2$ by data processing, since the classical divergence from a fair coin has value and first derivative zero at zero and second derivative $1/(1-z^2)\ge1$. Also $-x\le\sqrt{1-z^2}\le 1-z^2/2$. Maximizing the resulting quadratic over all real $z$ gives
$$
 C \le \Delta/2+\frac{\beta\Delta^2}{4(\beta\Delta+2)} .
$$
At $\beta\Delta=\log 3$ this is already strictly below $\Delta/\sqrt2$.

For either qubit example the upper bound needs only the rotation from the $X$ to the $Z$ basis, implemented with a clock as in Section 5, then dephasing in $Z$ by a controlled phase from a uniform zero-energy bath bit per copy. That dephasing conserves energy. Since the energy is diagonal at the output, the mean clock debit per use is at most the top eigenvalue of $D$ up to vanishing error. Clock entropy costs only $o(n)$ in total. So the counterexamples can be checked independently of the general decoder in Section 4.

## 2. Converse by comparing a bath statistic on two inputs

### Indistinguishability of all the discarded records

Let $\Psi\rho=\Psi\sigma$. Purify $\rho,\sigma$ to $r,s$ using the same reference space $T$. The pure outputs of $V\otimes I_T$ have the same $E$ reduction, so there is a unitary on $BT$ mapping the first purification to the second. In particular
$$
 \|(\Phi^{\otimes n}\otimes{\rm id})(|r^{\otimes n}\rangle\langle s^{\otimes n}|)\|_1=1 .
$$
Indeed trace norm maximizes the modulus of the overlap after a unitary on the retained registers. The same norm for the simulator is at least $1-\delta_n$ by the diamond bound, which applies to this rank-one cross operator. Purify its initial bath and resource separately and keep both purifiers. By the same overlap characterization, after a unitary on the retained registers the two actual purifications have overlap at least $1-\delta_n$. Consequently **any** common measurement on the final bath, returned resources and the two purifiers gives distributions at total variation distance at most $\sqrt{2\delta_n}$ for the two inputs, for small $\delta_n$. This is independent of the size of the simulator.

### A fluctuation bound with the returned resource included

Choose an eigenbasis of $\xi$ with positive eigenvalues $p_i$ on its support, and the energy basis of the Gibbs bath with energies $e_b$, counting degeneracies. Read the initial labels $i,b$ on the purifiers. On the final bath read energy $e_{b'}$. On the returned resources use one fixed eigenbasis of $\xi'_{\rho^{\otimes n}}$ with eigenvalues $q_j$, on **both** inputs. None of the initial or final resource eigenvectors need have definite energy. Consider the scalar observation
$$
 Y=\beta(e_b-e_{b'})+\log q_j-\log p_i .
$$
Set $Y=-\infty$ on a zero $q_j$. Such an event has zero probability under $\rho^{\otimes n}$. On that input,
$$
 \mathbb E_\rho Y=\beta\big[\operatorname{Tr} H'^{(n)}\widetilde\Phi_n(\rho^{\otimes n})
             -n\operatorname{Tr}H\rho-W_n(\rho^{\otimes n})\big]. \tag{2}
$$
This follows from conservation **in expectation** and the two spectral entropies. No two-point energy measurement is made on the clock.

For a subnormalized signal input $0\le X_n\le a I$ and a final signal projector $P$ of rank $b_0$, one has the subprobability inequality
$$
 \mathbb E_{X_n}\!\left[e^Y\,{\bf 1}_P\right]\le a b_0 . \tag{3}
$$
Indeed in the sum over the observed labels the factor $p_i e^{-\beta e_b}/Z_L$ becomes $q_j e^{-\beta e_{b'}}/Z_L$. At any fixed output basis vector in $P$, fixed $j,b'$, summing over the input signal basis and $i,b$ costs at most $a$ by the row norm of the unitary. The remaining weights sum to one. A final signal test commutes with all the records. This argument remains valid for degeneracies and a restricted input sector. It uses the *same bath partition function* on the two sides.

### Transfer of the upper tail

At $\sigma^{\otimes n}$ truncate the input to its spectral typical set with maximum eigenvalue $\exp[-n(S(\sigma)-u)]$. This discards mass $o(1)$ for each fixed $u>0$ by the law of large numbers applied to the nonzero eigenvalues. Choose the output spectral typical projector of $(\Phi\sigma)^{\otimes n}$ with rank at most $\exp[n(S(\Phi\sigma)+u)]$ and ideal missed probability $o(1)$. The real missed probability is at most $o(1)+\delta_n$. The input truncation is a positive substate of the original. Thus (3) and Markov's inequality give
$$
 \Pr_\sigma\{Y>n[S(\Phi\sigma)-S(\sigma)+3u]\}
 \le o(1)+\delta_n+e^{-nu}.
$$
This probability involves only the records, since the output test has now been removed. Transfer it to $\rho^{\otimes n}$ using the first paragraph of Section 2. To transfer the expectation, (3) on that input with $P=I$ also gives $\Pr_\rho(Y>z)\le(\dim B)^n e^{-z}$. For a fixed $K$ above both $\log\dim B$ and the displayed threshold per site, bound the excess above the threshold up to $nK$ by $O(n)$ times the small probability. Above $nK$ integrate the exponential upper bound. It follows that
$$
 \limsup_n n^{-1}\mathbb E_\rho Y\le S(\Phi\sigma)-S(\sigma)
$$
after $u\downarrow0$. No uniform continuity of the energy or entropy of the resources has been invoked. The signal energy error per copy is at most $\|H'\|\delta_n$. Equation (2) now gives the lower bound (1). The capacity converse with just one input would miss this restriction on the heat and entropy exchange.

## 3. Choosing the energy of the environment

For Hermitian $G$ on $E$ define
$$
 A_G=\max_\rho\{d(\rho)+\operatorname{Tr}G\Psi\rho\},\qquad
 B_G=\max_\sigma\{g(\sigma)/\beta-\operatorname{Tr}G\Psi\sigma\}.
$$
Then
$$
 R_*=\min_G (A_G+B_G). \tag{4}
$$
Indeed $g$ is concave. On $V\sigma V^\dagger$ it is the conditional entropy $S(E|B)$, concave by strong subadditivity. At each $z=\Psi\rho-\Psi\sigma$ maximize $d(\rho)+g(\sigma)/\beta$ with this difference fixed. The value function is finite, concave and upper semicontinuous on its compact convex domain by mixing and compactness. Zero is in the relative interior since the domain is centrally symmetric. A supporting affine majorant at zero exists by separation on the affine span (a vertical supporting plane there would contradict relative interior). Write its linear part as $-\operatorname{Tr}Gz$. This gives $A_G+B_G\le R_*$. The reverse holds for every $G$ by restricting to $z=0$. Adding a scalar to $G$ is immaterial. Fix one minimizer with an eigenvector $|0\rangle$ of energy zero, and let $Z_G=\operatorname{Tr}\exp(-\beta G)$.

## 4. Extracting work while keeping the channel output

Let $\gamma=e^{-\beta G}/Z_G$ and
$$
 h=\log Z_G-\beta B_G
 =\min_\sigma\big[S(\Phi\sigma)-S(\sigma)+\beta\operatorname{Tr}G\Psi\sigma+\log Z_G\big]\ge0 .
$$
The minimized quantity is $D_{\rm rel}(V\sigma V^\dagger\| \Phi\sigma\otimes\gamma)$. We adapt the conditional erasure strategy of [Faist, Berta and Brandão, Sections 6–7](https://arxiv.org/pdf/1911.05563#page=28). The required test and its unitary implementation are detailed here. This step requires no intertwining of $V$ with the signal Hamiltonians.

**Projector.** For fixed $s>0$ construct a projector $P$ on $B^n E^n$ invariant under simultaneous permutations and commuting with both total output and total environment Hamiltonians. It has
$$
 \begin{aligned}
 \sup_{\omega_n}\operatorname{Tr}[(I-P)V^{\otimes n}\omega_n (V^{\otimes n})^\dagger]
   &\le {\rm poly}(n)e^{-c_s n},\\
 \operatorname{Tr}_{E^n}[(I\otimes\gamma^{\otimes n})P]
   &\le {\rm poly}(n)e^{-n(h-s)} I_{B^n}
 \end{aligned}\tag{5}
$$
for some $c_s>0$. Here the supremum includes all entangled signal states.

To see this, use the Young-diagram projectors for the simultaneous permutations on $(BE)^n$ and for the permutations on $B^n$ alone, and the exact energy projector for $G^{(n)}$ on $E^n$. Denote them by $P_\lambda,Q_\mu,L_e$, tensoring identities as needed. They commute. In particular $Q_\mu$ is central in the $B$ permutation algebra, and $L_e$ is permutation invariant. The total Hamiltonians commute with each of the projectors. Retain the joint labels satisfying
$$
 S(\mu/n)-S(\lambda/n)+\beta e/n+\log Z_G\ge h-s ,
$$
using Shannon entropy of row frequencies. There are polynomially many labels in fixed dimensions, even for irrational energy spacings.

Here are details of the estimates from Schur–Weyl duality. In fixed dimension the unitary multiplicity of the permutation irrep with label $\lambda$ is polynomially bounded by the Weyl dimension formula. The hook formula, with $d_0$ rows padded by zeros, gives permutation dimension
$$
 n!\frac{\prod_{i<j}(\lambda_i-\lambda_j+j-i)}
            {\prod_i(\lambda_i+d_0-i)!}
   = e^{nS(\lambda/n)}\,{\rm poly}(n)^{\pm1},
$$
where the last notation permits bounds above and below by polynomial factors, by the multinomial bounds. For a product state of ordered spectrum $p$, the operator norm in this block is at most $\prod_i p_i^{\lambda_i}$ since all weights are dominated by the highest weight $\lambda$ (or count entries at most $j$ column by column in a semistandard tableau). Zero eigenvalues follow by continuity. Thus its label probability is at most $\mathrm{poly}(n)\exp[-nD_{\rm rel}(\lambda/n\|p)]$. This is the [spectrum estimation bound](https://arxiv.org/abs/quant-ph/0102027). Applying it to the joint and reduced states, using entropy continuity on the fixed simplexes and bounded-variable concentration for the energy, shows exponentially small rejection uniformly over $\sigma^{\otimes n}$. The two spectra need not commute with the local energies of the state. Only the projectors commute.

To pass to all inputs, the positive pulled-back rejection operator commutes with permutations. Twirl any input by permutations and purify the resulting density by vectorizing its square root. This gives a unit vector in the symmetric subspace of $n$ pairs of input and copy. Its density is bounded by that subspace projector, which is the Haar mean of tensor powers of pure-state densities times $\binom{n+(\dim A)^2-1}{(\dim A)^2-1}$ by unitary invariance. Tracing the copy and testing gives the polynomial overhead, as in [postselection](https://arxiv.org/abs/0809.3019).

Finally $\operatorname{Tr}_{E^n}(P_\lambda Q_\mu L_e)$ is positive, supported on $Q_\mu$ and commutes with all $B$ permutations. Its norm is at most its trace divided by the permutation dimension at $\mu$, by Schur's lemma. The trace is at most the rank of $P_\lambda$. Weighting by $e^{-\beta e}/Z_G^n$ and using the retention condition proves the second bound of (5).

**Coherent position decoding.** Suppose $h>2s$ and set $M=\lfloor e^{n(h-2s)}\rfloor$. Take an initially uniform zero-energy register $J$ of size $M$ and $M$ independent thermal $E^n$ slots. Swap the actual $E^n$ into slot $j$ controlled on $J=j$. The original register now holds a fresh thermal block independent of the rest. Put $P_i=P$ on $B^n$ and slot $i$. Use the square matrix
$$
 T=\sum_{i=1}^M |1\rangle\langle i|_J\otimes P_i .
$$
It commutes with total energy. In each energy sector take an extended unitary polar factor $U$ with $T=U\sqrt{T^\dagger T}$. For a unit vector $v=|j\rangle|\zeta\rangle$ purifying the conditional post-swap state (with all reference systems untouched),
$$
 \begin{aligned}
 \|(U-T)v\|^2&\le\|(I-T^\dagger T)v\|^2\\
 &=\|(I-P_j)\zeta\|^2+\sum_{i\ne j}\|P_iP_j\zeta\|^2.
 \end{aligned}
$$
The inequality is $(1-\sqrt x)^2\le(1-x)^2$ for $x\ge0$. The first probability is exponentially small by (5). Each other term is at most $\mathrm{poly}(n)e^{-n(h-s)}$ since slot $i$ is still thermal and independent after the unnormalized $P_j$ projection. This is why the operator bound in (5) is useful. Their sum is exponentially small. Also $Tv$ differs from $|1\rangle|\zeta\rangle$ by the first rejection amplitude. The unitary therefore resets $J$ with vanishing error while preserving the entire post-swap state, uniformly including references. The thermal slots can be discarded. For $h\le2s$ take $M=1$ and just swap out $E^n$. This costs at most $2s$ nats per copy in the rate estimate. No postselection on a successful measurement is used in the protocol.

## 5. A clock with explicit energy accounting

Start the physical $E^n$ register in $|0\rangle^{\otimes n}$. We implement the isometry from this input sector using a finite ladder for each energy label of $H,H',G$. A label of energy $a$ has coordinate step energy $a$. Negative or zero steps are harmless on a finite register, and a fixed scalar can shift its ground energy to zero. Let $r$ be the total number of coordinates, fixed in $n$. For an input basis string $x$ write $u(x)$ for its vector of energy-label counts. For output strings $b,e$ write $v(b,e)$ for their joint counts in the corresponding other coordinates. If $a$ denotes the vector of step energies, their energies are $a\cdot u(x)$ and $a\cdot v(b,e)$.

On clock basis vectors $k$ in an interior cube with at least $n$ sites of margin on each side, perform
$$
 |x,0^n,k\rangle\ \longmapsto\
 \sum_{b,e}(V^{\otimes n})_{be,x}
 |b,e,k+u(x)-v(b,e)\rangle .\tag{6}
$$
Total energy agrees term by term. In the overlap of two images the condition on the clock labels is $k+u(x)=k'+u(x')$ independently of the output label. Isometry of $V^{\otimes n}$ therefore gives orthonormality. Complete this prescription to a unitary within each total-energy eigenspace of the common carrier, register and clock. This includes the fixed-signal-Hamiltonian case without any switch. Incommensurable gaps require no rounding.

In each coordinate use on $1\le j\le m$ the normalized amplitudes $\sqrt{2/(m+1)}\sin(\pi j/(m+1))$, translated into the interior. Take the product state $f$ of these packets. In Fourier variables on the integer lattice (zero extension outside the box), the action on the signal and $E^n$ at phase $\theta$ is a tensor power of $V$ with input and output diagonal phases. With Fourier convention $\widehat f(\theta)=\sum_k f_k e^{ik\cdot\theta}$ the entries gain the factor $e^{i(u-v)\cdot\theta}$. On one copy the operator norm change is at most $3\max_j|e^{i\theta_j}-1|$ by the three registers. Telescoping the tensor product, using Parseval and the one-step packet overlap $\cos(\pi/(m+1))$, bounds the vector error relative to an untouched clock and ideal dilation by
$$
 \frac{3\pi n\sqrt r}{m+1}.\tag{7}
$$
This bound holds with an arbitrary reference. The output after discarding the clock is exactly the average of the phased isometries with density $|\widehat f|^2$ relative to normalized Haar measure. The padding ensures no wraparound. Taking $m=n^2$ suffices for the work rate. In particular the log dimension is $O(\log n)$ while the energy range can be superlinear. Section 6 tunes the coherence more precisely.

**Net balance.** Apply Section 4 after (6). Trace distance contracts under the remaining operations. The signal channel is close in diamond norm, and the reset of $J$ is uniformly accurate. Let $\bar\rho$ be the average of the $n$ input one-site marginals of any signal state. By exact energy conservation during (6), the initial minus final mean clock energy divided by $n$ is
$$
 d(\bar\rho)+\operatorname{Tr}G\Psi\bar\rho+o(1)\le A_G+o(1).
$$
Here only the **bounded per-site** energies of $B^n E^n$ were estimated by trace distance. The clock is left alone thereafter. Its entropy change is $O(\log n)$. The ancillary register $E^n$ starts in a pure eigenstate at zero energy and ends in $\gamma^{\otimes n}$, a debit of $n\log Z_G/\beta$. The debit on $J$ is $-\log M/\beta+o(n)$ by continuity of entropy at a pure state in dimension $M$ (the entropy is at most the binary error entropy plus the error times $\log M$). These are separate marginal accounts, with the joint debit no larger by subadditivity. Consequently
$$
 \limsup w_n\le A_G+(\log Z_G-h+2s)/\beta=R_*+2s/\beta .
$$
This proves (1) by taking $s$ small. A single sequence attaining the rate follows by decreasing $s$ in stages, choosing each starting block size so that the uniform errors from (5) and the decoder are already small for all larger sizes. The protocol can require exponentially many thermal slots. This is a work theorem, not an efficient circuit synthesis result.

## 6. Coherence needed for the universal approximation

Use the symmetric-logarithmic-derivative QFI $\mathcal F(\xi,H_R)$ of the **initial** resource for time translations, with pure-state value four times the energy variance. Set
$$
 a_*=\max_{\Psi\rho=\Psi\sigma}|d(\rho)-d(\sigma)|.
$$
This gives three regimes. For definiteness take any target full diamond tolerance $\epsilon_n\downarrow0$ with $\log(1/\epsilon_n)=o(n)$. The converse bounds do not need this restriction. The achievable bounds are simultaneous with net work rate (1).

* If $a_*>0$, the required QFI has order $\Theta(n^2/\epsilon_n)$.
* If $a_*=0$ and the channel is not time covariant, $R_*=C$. Initial QFI $O(n/\epsilon_n)$ suffices and $\Omega(n)$ is necessary. Thus the infimum polynomial exponent for merely vanishing error is one, versus two in the preceding regime. We do not assert matching accuracy dependence in this middle case.
* A time-covariant channel needs no coherence at this rate.

The condition $a_*=0$ means precisely that $D$ is in the real image of $\Psi^*$ on Hermitian operators, the Hermitian Kraus span. Indeed a Hermitian element of $\ker\Psi$ is traceless and is a multiple of a difference of two states in the same fiber, by its positive and negative parts. Take orthogonal complements. The channel-metrology dichotomy associated with this span is established in [Zhou and Jiang](https://arxiv.org/abs/2003.10559). We use it here for a resource budget with an explicit gain in the bound as accuracy increases. The QFI is distinct from the net work.

### 6.1 Lower bounds

Write $\delta$ for the actual full diamond error and $\xi_t=e^{-itH_R}\xi e^{itH_R}$. Using this program state in the same conserving unitary implements the orbit of the actual channel,
$$
 \widetilde\Phi_{n,t}
 ={\rm Ad}_{e^{-itH'^{(n)}}}\circ\widetilde\Phi_n\circ
   {\rm Ad}_{e^{itH^{(n)}}}.
$$
This follows by moving the total time translation through the device, using stationarity of the Gibbs bath. For any contraction $K$ on the program, let $X=(K+K^\dagger)/2$ and $Y=(K-K^\dagger)/(2i)$. Then $X^2+Y^2\le I$. For a Hermitian observable $Y$,
$$
 |\partial_t\operatorname{Tr}(\xi_tY)|^2\le\mathcal F(\xi,H_R)\,\operatorname{Var}_{\xi_t}Y .
$$
This is Cauchy–Schwarz applied to the centered observable and the symmetric logarithmic derivative $L_t$, defined by $\dot\xi_t=(L_t\xi_t+\xi_t L_t)/2$ and $\mathcal F=\operatorname{Tr}\xi_tL_t^2$. The same argument shows that QFI is the supremum of the derivative squared divided by variance, taking $Y=L_t$ at the point of evaluation if nonzero.

Take purifications $r,s$ achieving $a_*$ and let $W$ carry $(V\otimes I)r$ to $(V\otimes I)s$ on the retained systems as in Section 2. Evaluate
$$
 f(t)=\operatorname{Tr}W^{\otimes n}
   (\widetilde\Phi_{n,t}\otimes{\rm id})(|r^{\otimes n}\rangle\langle s^{\otimes n}|).
$$
This is $\operatorname{Tr}\xi_t K$ for a contraction. Pull the output unitary back through the total isometry (purifying the bath) and take its matrix element between the two unit input vectors. For the ideal channel the corresponding expression is the $n$th power of a single-copy overlap equal to one at zero. Differentiating the two vectors $V_t r,V_t s$ with $V_t=(e^{-itH'}\otimes I)V e^{itH}$ and identities on references gives derivative $i n[d(\sigma)-d(\rho)]$ there. The actual real part at zero is at least $1-\delta$, and the derivative error is at most $2n(\|H\|+\|H'\|)\delta$ by differentiating the two exterior conjugations on the channel difference. Since the variance of $Y$ is at most $1-(1-\delta)^2$, for $0<\delta<1$ this yields
$$
 \mathcal F(\xi,H_R)\ \ge\
 \frac{n^2 [a_*-2(\|H\|+\|H'\|)\delta]_+^2}{2\delta-\delta^2}. \tag{8}
$$
If $\delta=0$ and $a_*>0$ the zero variance is incompatible with the nonzero derivative. This lower bound holds regardless of the net work debit.

For any noncovariant channel the generator of the single-copy orbit is nonzero at zero, since otherwise the group law would give a constant orbit. Some input and binary effect give a probability with nonzero derivative $b$. At $t=T/\sqrt n$ the product experiment separates the two means of its count by at least $|b|T\sqrt n/2$ for large $n$. Each variance is at most $n/4$. A midpoint test and Chebyshev's inequality give a fixed positive probability difference for sufficiently large fixed $T$. The actual diamond error at either endpoint goes to zero. On the program this test is a single effect, with derivative at most $\sqrt{\mathcal F}/2$ at all times. Integration gives $\mathcal F=\Omega(n)$.

### 6.2 Clock construction for the upper bounds

When $a_*=0$ choose $G$ so that $D+\Psi^*G=cI$ with its zero energy fixed as in Section 3. Then $A_G=c,\ B_G=C-c$. In the other case use the minimizer from (4). In either case take a packet as in (6) with $m$ of order $n/\epsilon_n$ with a sufficiently large prefactor. By (7) the isometric implementation has full trace-norm error at most $\epsilon_n/4$ on the joint output with references. This also bounds the diamond error on the dilation channel, using the characterization by input states with a reference (or the rank-one trace-norm bound on two isometries).

Instead of this pure clock use the state obtained by averaging its time translates for centered Gaussian time of variance $1/L^2$. The mixture itself is the supplied resource, with no retained time label. Its QFI is at most $L^2$. Indeed time translation shifts the Gaussian mean. For any observable the derivative of its average is the covariance of its conditional expectation with the Gaussian score, of variance $L^2$. The variance of the conditional expectation is bounded by the total quantum variance, so the variational characterization above applies. This can be a very mixed clock. Its entropy and that of its return are at most $r\log(m+2n+O(1))=o(n)$.

By covariance of (6), the averaged dilation channel is within $\epsilon_n/4$ of the Gaussian average of the isometric channels of
$$
 W_t=V_t^{\otimes n},\qquad V_t=e^{-it(H'\otimes I+I\otimes G)}V e^{itH}.
$$
Here the initial $E$ is stationary. In general $\|\dot W_t\|=O(n)$, $\|\ddot W_t\|=O(n^2)$ uniformly. When $a_*=0$, multiply $V_t$ by the irrelevant phase $e^{ict}$ to get $V_t^\dagger\dot V_t=0$ at every $t$, by the equation defining $c$. Then $\|\dot W_t\|=O(\sqrt n)$ since the terms differentiated at distinct sites have orthogonal ranges. In $\ddot W_t$ the single-site second derivative terms sum to $O(n)$ by the triangle inequality. The two-site terms from distinct unordered pairs have orthogonal ranges by the same cancellation, so their sum is also $O(n)$. Constants here may depend on the fixed channel and Hamiltonians.

The second derivative of the channel $X\mapsto W_t X W_t^\dagger$ has diamond norm at most $2\|\ddot W_t\|+2\|\dot W_t\|^2$. The linear term integrates to zero. The Gaussian-averaged error is thus $O(n^2/L^2)$ in general and $O(n/L^2)$ in the centered case. Take $L^2$ a sufficiently large constant times $n^2/\epsilon_n$ or $n/\epsilon_n$, respectively. Use the remaining error budget for Section 4, which has exponentially small errors at each fixed slack. The stage construction can decrease the slack slowly enough because $\log(1/\epsilon_n)=o(n)$. This proves the upper bounds with the work calculation of Section 5 unchanged. The pure packet also returns within vanishing trace distance in the joint approximation (7), and the time-averaged version retains this marginal property by covariance and convexity.

For a time-covariant target the Choi matrix commutes with the generator $-H^T\otimes I+I\otimes H'$. Diagonalize it in the energy-difference spaces to obtain Kraus matrices $K_j$ with $H'K_j-K_jH=\omega_j K_j$. Assign $G_j=-\omega_j$ on their environment labels, adding an unused level at zero if necessary. The isometry now preserves energy exactly and extends without a clock. Here $D+\Psi^* G=0$ and the erasure construction still works. Adding an unused level does not change the pair constraint or (4).

## 7. Scope

For unrestricted growing coherence the proposed rate is possible precisely when (1) equals $C$ in this net-work model. The qubit obstruction is independent of clock size, initial energy or dimension. It relies on a Gibbs bath, energy conservation, universal diamond accuracy and charging all independent nonthermal resources. It does not deny the optimality of $C$ for Gibbs-preserving maps, or the fixed-input protocols in the literature. If a different convention were to assign zero cost to returning a resource merely close in trace distance despite a macroscopic energy loss, (2) would no longer represent that convention's debit. No such exemption is used here.

[Sources and finite verification](README.md)
