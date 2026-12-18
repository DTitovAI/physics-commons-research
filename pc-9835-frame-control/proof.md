# Certifying sampling error from linear XEB with faults inside the randomizing circuit

Denis Titov · Independent researcher · [PC-9835](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9835)

## 1. What is certified

Use $d=2^n$, $n\ge1$. For a specified circuit $C$, let $p$ be its ideal law, $q$ the law actually sampled and define
$$
S(p,q)=d\sum_x p_xq_x-1,\qquad J(p)=S(p,p),\qquad
T(p,q)=\tfrac12\sum_x|p_x-q_x|.
$$
The target is $T$ for that same circuit. We give an explicit ensemble and local-fault assumptions with a finite, one-sided certificate. The conditions allow arbitrarily many, possibly correlated Pauli faults **inside** the compiled randomizing block, arbitrary preparation errors before it and a quantified calibration allowance. There is no global white-noise assumption. The theorem concerns the sampled circuit, including its randomizing block. It does not estimate a circuit with that block removed.

There are three complementary versions.

* Sections 2–4 give a scalable statistical bound under stated causal local noise assumptions. Ideal probability evaluation is needed, as in the question. Its computational cost is separate.
* Section 5 gives another sufficient condition, including certain coherent local miscalibrations, and shows sharpness of the collision comparison.
* Section 6 gives the exact score-only answer for any fixed finite calibrated list of candidate fault histories, allowing arbitrary mixing weights. It can cost exponential time. Section 7 gives a one-qubit obstruction to unrestricted certification.

## 2. Ensemble, assumptions and confidence bound

**Circuit.** Start with any fixed ideal pure-state preparation, or an arbitrary circuit prefix with pure ideal output. Append $s\ge0$ independent rotations
$$
R_P=\exp(-i\pi P/8)
$$
about independent uniform nonidentity Hermitian Pauli strings (one canonical sign per string). Finish with an independent uniform $n$-qubit Clifford $K$, followed by computational measurement. A rotation is implemented by Clifford conjugation of a single-qubit phase gate, up to global phase. One can synthesize it by mapping each occupied site to the $Z$ basis, accumulating its parity on one site and uncomputing. Clifford gates can be compiled to one- and two-site gates, using swaps on a connected architecture. These are part of the tested circuit. Circuit selection is uniform on the indicated axes and Clifford, not on the set of their compiled words.

**Reference noise model.** The prefix output may be an arbitrary density matrix independent of the fresh suffix seeds. It can be conditioned on a hidden classical past. Within the suffix, allow Pauli insertions on the sites of the elementary gates, including inside the rotations, swaps and final Clifford. Allow Pauli readout flips. Faults may be correlated, have variable rates and have large total weight. The following causality conditions are used.

1. Given the past including the current state, the next rotation axis is uniform. Within that rotation block the Pauli history can depend on the current axis and previous history.
2. The final Clifford is uniform independently of the preceding state. The Pauli history during its implementation may depend on that Clifford.

Here “Pauli history” means a classical random sequence of unitary Pauli insertions, without measurement-induced filtering of the input. A causal mixture of pure starting states and trajectories is sufficient. One implementation draws and discloses the seeds block by block. Time-ordered simulation with a fixed local stochastic noise process independent of future compiled gates also suffices. The law $q_0$ of the reference model for a fixed $C$ averages over the hidden noise, including fresh randomization within a shot.

**Calibration.** Permit $T(q,q_0)\le\tau$, pointwise for the circuit, or on a separate calibration event. Section 4 gives examples of how to justify or falsify the assumptions. For the shot statement take $m$ independent samples from $q$ conditional on $C$.

Set
$$
\mu=\frac{d-1}{d+1},\quad
\kappa=\frac{d(d+3)}{4(d^2-1)},\quad
M_s=\frac{4d}{d+3}+(1-\kappa)^s\left(d-\frac{4d}{d+3}\right),\quad
V_s=\frac{2d((d+1)M_s-2d)}{(d+1)^2(d+2)} .
\tag{1}
$$

**Theorem.** Fix an exceptional fraction $0<\eta<1$ and a shot failure probability $0<\delta<1$. Except on a fraction at most $\eta$ of circuit draws, for each circuit satisfying the calibration condition the following holds with conditional probability at least $1-\delta$. Choose $B>0$ before seeing the shots and put
$$
\widehat S_B=\frac{1}{m}\sum_{i=1}^m\min\{d p_{X_i},B\}-1,\qquad
L=\widehat S_B-B\sqrt{\frac{\log(1/\delta)}{2m}}-B\tau .
\tag{2}
$$
Then
$$
\boxed{\quad
T(p,q)\le \min\left\{1,\ \tau+\sqrt{\frac{[\mu+\sqrt{V_s/\eta}-L]_+}{2}}\right\}.\quad}
\tag{3}
$$
Here $[a]_+=\max(a,0)$. A negative untruncated radicand signals a failed assumption or a statistical exception and should trigger an inconsistency report. If $B\ge d\max_x p_x$, (2) uses the ordinary measured linear XEB score. In particular $B=d$ always works. For a smaller cap subtract the **observed excess** $m^{-1}\sum_i(dp_{X_i}-B)_+$ from that same empirical score. Clipping only sacrifices lower-bound information. A certified additive error at most $e$ on each evaluated $dp_{X_i}$ is accommodated by subtracting $e$ from $L$. Multiple data-dependent choices from a predeclared finite menu require simultaneous confidence bounds, for instance by a union bound.

The exceptional set is allowed to depend on the noise process. The statement is uniform in the choice of admissible process in the sense that each such process obeys the same bound. It does not allow a different anticipatory process chosen after seeing all seeds. The joint failure probability is at most $\eta+\delta$ plus any separate calibration failure probability. There is no claim of confidence conditional on selection by high observed scores.

### The statistical reduction

For any two laws, Cauchy–Schwarz and polarization give
$$
T(p,q_0)^2\le \tfrac14 d\|p-q_0\|_2^2
=\tfrac14[J(p)+J(q_0)-2S(p,q_0)] .
\tag{4}
$$
The missing observable is $J(q_0)$. Denote a hidden pure trajectory law by $p_\xi$, so $q_0=\mathbb E[p_\xi\mid C]$. It suffices that the ideal and hidden trajectory collision scores each satisfy
$$
\mathbb E[(J-\mu)_+^2]\le V_s
\tag{5}
$$
over their respective draws. Indeed $J$ is convex and the positive-part square is increasing and convex. Conditional Jensen, then convexity for the average with the ideal score, give
$$
\mathbb E\left[\left(\tfrac12(J(p)+J(q_0))-\mu\right)_+^2\right]\le V_s.
$$
Markov's inequality gives the claimed fraction. There is no union over fault histories. For fixed $C$ Hoeffding's one-sided bound on $[0,B]$ and the calibration allowance imply $S(p,q_0)\ge L$. Combine (4) with the triangle inequality. This proves (3) once (5) is established.

## 3. Why the compiled noisy circuit satisfies the reduction

### Collision statistics in a random Clifford basis

Write $a_P=\operatorname{Tr}(\rho P)$ for a pure state and $M=\sum_P a_P^4$. Use one Hermitian representative for each binary Pauli label, including identity. Then $\sum_P a_P^2=d$ and $M\le d$. For the commutation sign $\chi(P,Q)=\pm1$ one has
$$
\sum_Q\chi(P,Q)a_Q^2=d a_P^2.
\tag{6}
$$
Indeed $d\operatorname{Tr}(\rho P\rho P)$ has the expansion on the left and purity gives the right side. Weighted sums over ordered commuting and anticommuting pairs of $a_P^2 a_Q^2$ are $(d^2+dM)/2$ and $(d^2-dM)/2$.

For a uniform Clifford followed by computational measurement, the pulled-back diagonal Pauli subgroup is a uniform maximal isotropic label space $\mathcal L$. The uniformity facts used below follow from symplectic basis extension. A nonzero label or an ordered independent commuting pair extends to a symplectic basis, and the map between two such bases is implemented by a Clifford. To see the latter, use the one-dimensional common positive eigenspace of the new commuting $Z$ generators as the image of the zero ket. The new commuting $X$ generators translate it into an orthonormal eigenbasis and implement the prescribed Pauli action. Thus each nonzero label has inclusion probability $1/(d+1)$. Each ordered distinct nonzero commuting pair has joint probability $2/[(d+1)(d+2)]$ for $d\ge4$, by counting $(d-1)(d-2)$ pairs in $\mathcal L$ out of $(d^2-1)(d^2/2-2)$. For $d=2$ the pair sum is empty.

Parseval on the measured bit strings gives $J=\sum_{P\in\mathcal L\setminus\{I\}} a_P^2$. Thus
$$
\mathbb E_K J=\mu,\qquad
\mathbb E_K J^2=\frac{M-1}{d+1}+
\frac{2[(d^2+dM)/2-2d-M+2]}{(d+1)(d+2)} .
\tag{7}
$$
The subtractions in brackets remove the identity row and column and the remaining diagonal. Subtracting $\mu^2$ gives the variance in (1) with $M$ in place of $M_s$. Pauli faults anywhere inside the compiled final Clifford commute forward through Clifford gates to a final Pauli. It only permutes output labels and changes phases, leaving $J$ unchanged for each trajectory, even if the permutation depends on $K$.

### One rotation with internal faults

For a fixed axis $P$ partition anticommuting labels into pairs $Q,iPQ$ modulo sign. Their two coefficients rotate by $45$ degrees. A pair $a,b$ contributes
$$
\frac{(a+b)^4+(a-b)^4}{4}=\tfrac12(a^4+b^4)+3a^2 b^2
$$
afterward. Commuting coefficients are unchanged. The result is independent of either sign or a preceding Pauli, which only changes signs of coefficients. For faults during a Clifford, one single phase gate and its inverse basis change, propagation through the Clifford parts leaves one Pauli before and one after the non-Clifford gate. Equivalently the implemented unitary is a Pauli times $R_{\pm P}$ up to phase. The same fourth-moment update therefore applies.

Every nonidentity $Q$ anticommutes with $d^2/2$ choices of $P$. Ordered pairs $(P,Q)$ with anticommutation map bijectively to ordered anticommuting $(Q,iPQ)$ on labels modulo sign. Consequently (6) yields
$$
\mathbb E[M'\mid\rho]
=M-\frac{d^2(M-1)}{4(d^2-1)}+\frac{3(d^2-dM)}{4(d^2-1)}
=(1-\kappa)M+\kappa\frac{4d}{d+3}.
\tag{8}
$$
This is a conditional expectation over the fresh axis. In particular the sign of the rotation can depend arbitrarily on that axis. Iterating from $M\le d$ and using (7) gives (5) for the ideal trajectory and the reference trajectories. Mixed input states can be resolved into pure states before the fresh randomness. This completes the proof of (3).

### Cost and nonvacuity

We have $V_s\le 4/d+2(3/4)^s$ from (1), since $1/4<\kappa<1$ and the limiting variance is $4d^2(d-1)/[(d+1)^2(d+2)(d+3)]$. Thus, at sufficiently large dimension, logarithmically many non-Clifford rotations in the desired inverse precision and confidence suffice for the circuit term. Clifford compilation and classical computation of ideal probabilities are separate costs.

For honest ideal samples the cap can be chosen independently of dimension. In the same Clifford measurement
$$
\mathbb E_K[d^2\textstyle\sum_x p_x^3]=\frac{6d^2}{(d+1)(d+2)}.
\tag{9}
$$
Indeed Fourier expansion of the cube gives an identity term one, a term $3(d-1)/(d+1)$ and $2(d-1)(d-2)/[(d+1)(d+2)]$. For the last term, expand $d^2\operatorname{Tr}\rho^3$ in ordered Pauli pairs, keeping the multiplication signs. Anticommuting terms cancel by interchange. Removing identity and the three coincidence cases subtracts $1+3(d-1)$. Each remaining commuting pair has the joint inclusion probability above. Thus the expected clipping loss is at most $6/(4B)$ by $(y-B)_+\le y^2/(4B)$ for $y\ge0$.

For example set $\tau=0$ and $a=\sqrt{V_s/\eta}$. Except on an additional fraction at most $2\eta$ of ideal draws, $J(p)\ge\mu-a$ and clipping loss is at most $3/(2B\eta)$ by Chebyshev and Markov. With an additional shot failure probability $\delta$, the reported upper bound in (3) is at most
$$
\sqrt{a+\frac{3}{4B\eta}+B\sqrt{\frac{\log(1/\delta)}{2m}}}.
\tag{10}
$$
These conservative terms can all be made small with polynomial shot cost in inverse target accuracy and failure probability. For genuinely noisy data the measured score determines whether the resulting bound is useful.


### Ordinary scores without a cap and robust blocks

Let $R(f)=d^2\sum_x f_x^3$ and let $W_C=d^2\sum_x q_{0,x}p_x^2$ be the raw second moment of the unshifted score under the reference device. Pointwise Young's inequality gives
$$
W_C\le (2R(p)+R(q_0))/3,\qquad
\mathbb E_C W_C\le c_d:=6d^2/[(d+1)(d+2)].
\tag{11}
$$
Indeed (9) applies to each pre-final pure state averaged over the fresh Clifford. Final Paulis preserve $R$ even when chosen using that Clifford. Convexity of $R$ passes this to the mixture. No independence between ideal and noisy probabilities is needed.

Reserve an additional circuit exception $\eta_2$ and use $W_*=c_d/\eta_2$ by Markov, or use any direct bound $W_C\le W_*$ when available. Under the exact reference model ($\tau=0$), (3) holds with **just the ordinary empirical linear XEB score** $\widehat S$ and
$$
L=\widehat S-\sqrt{W_*/(m\delta)}.
\tag{12}
$$
This is Chebyshev's inequality at fixed circuit. Total circuit exception is at most $\eta+\eta_2$. The statistical cost at fixed confidence is independent of $d$.

For logarithmic dependence on shot confidence or nonzero $\tau$, take an odd number $a\ge8\log(1/\delta)$ of disjoint equal batches, each of size $b\ge1$ with $ab\le m$ and $b\tau\le1/8$. Let $D$ be the median of their ordinary linear XEB scores. Use
$$
L=D-\sqrt{8W_*/b}.
\tag{13}
$$
A reference batch deviates from $S(p,q_0)$ by more than the square-root term with probability at most $1/8$. Its distribution can change by at most $b\tau$ in TV upon replacing the sampled law. A majority failure has probability at most $\exp(-a/8)$ by independence and Hoeffding. Thus (13) also gives a two-sided error guarantee, with $\tau$ still added outside the square root in (3). All three score procedures are alternatives to be chosen in advance or covered by simultaneous bounds.

For a precise ideal-sample consequence take $\tau=0$, $a$ the smallest admissible odd number and $b=\lfloor m/a\rfloor$. Except for at most $2\eta+\eta_2$ of circuit draws, including the possible ideal lower tail, (13) on ideal samples gives a reported upper bound at most
$$
\sqrt{\sqrt{V_s/\eta}+\sqrt{8W_*/b}}
$$
with probability at least $1-\delta$. Thus for fixed circuit exception the shot requirement is $O(\varepsilon^{-4}\log(1/\delta))$ for TV target $\varepsilon$, provided $V_s/\eta\le\varepsilon^4/4$. This follows by taking $b\ge32W_*/\varepsilon^4$. The next sharpness result concerns a wider class and does not give a lower bound specific to the random Clifford suffix.

## 4. Noise checks and limits of calibration

Here is one sufficient experimental model with a route to local checks. The concentration proof is conditional on this model. An arbitrary black box cannot be validated by the XEB samples alone.

**Stochastic insertions.** Gate-local stochastic Paulis, including deterministic frame errors or entire correlated bursts, already have the required form if the suffix seeds are fresh. Correlations within a shot do not justify treating repeats of one circuit as independent. Reset the device and any relevant memory between independent trials, or supply a separate concentration bound for the sampled score.

**Fresh Pauli frames.** Suppose a noisy implementation of an intended elementary gate $G$ has an error channel $\mathcal E$ after the intended operation on its small support. Randomized implementations realize $TG$ with that same subsequent noise, followed by a tracked or implemented inverse frame $T^\dagger$, for a fresh uniform Pauli $T$. The required gate-independence is only with respect to this twirling choice after accounting for the intended gates and past. Expand the local error Kraus operators as $\sum_P c_{jP}P$. Averaging the conjugations kills every $P\ne Q$ cross term by character orthogonality. The conditional error becomes the mixture of Paulis with probabilities $\sum_j|c_{jP}|^2$. This averaging is repeated within the shots defining $q_0$ for **one** logical circuit $C$. If the frame operations themselves change the noise, the residual must be bounded.

The same calculation permits a memory initially independent of the data at the entrance to the suffix. For a joint interaction expand each Kraus operator as $\sum_P P\otimes B_{jP}$. The twirl gives a sum of Pauli actions tensored with memory instruments $\sigma\mapsto\sum_j B_{jP}\sigma B_{jP}^\dagger$. Conditioning on a Pauli history preserves product form on each branch. The weights may be correlated across gates. For this implementation argument use a fresh independent frame per interaction. After undoing or tracking a frame, the subsequent error process in logical coordinates must be independent of the raw value of that old frame, including its use by a classical controller. The implemented correction for tracking the frame is allowed. Intended gates and the already generated logical history may still matter. More precisely, the continuation maps at each fixed logical history must be the same for every value of the eliminated frame. Then linearity lets one average that frame before applying the continuation. Iterate in chronological order. An implementation with label-dependent continuation needs a separate proof of the stochastic model in §2 or a bound charging the discrepancy to the calibration allowance. Initial separable correlations can be included by conditioning on a classical preparation label. For an uncontrolled entangled memory at the entrance we make no such claim.

**Why classical feedback matters.** As pointed out by Xinglang Zhang and Zhiqing Cui in [review #2590](https://github.com/OpenRSI-Foundation/physics-commons/issues/2590), even a single bit of an earlier frame can invalidate the step. Take two framed identities on $|+\rangle$. A fixed first error $R_z(\pi/2)$ acts in logical coordinates as a rotation of $X$ to $tY$, with $t$ the uniform sign of $T^\dagger Z T$ relative to $Z$. Choose the second error to be $I$ for positive sign and $Z$ for negative sign. A fresh twirl leaves those Pauli channels unchanged. The final expectation of $Y$ is one. Every stochastic Pauli trajectory on the two identities instead ends at an $X$ eigenstate, giving expectation zero. This qualification concerns the local sufficient implementation condition. The explicit trajectory assumption and inequality (3) do not change.

**A quantified allowance.** For Markovian local gates, characterize the implemented frame-averaged map on a gate-sized support. With the convention $\Delta_j$ is half the diamond distance to the chosen local Pauli model after removing the ideal action, a telescoping replacement argument gives
$$
\tau\le\min\left(1,\sum_j\Delta_j+\Delta_{\rm read}\right)
$$
in the sense that this right side is an admissible allowance. The readout contribution is a worst-case TV calibration error. To obtain conservative gate estimates with trusted preparations and measurements, use an informationally complete input set (or a maximally entangled input and process tomography). Put simultaneous confidence intervals on the reconstructed normalized Choi matrices. The half diamond norm is at most the local input dimension times the half trace norm of the normalized Choi difference, by expressing each purified input as a filter on a normalized maximally entangled state of operator norm at most the square root of that dimension. The dimension in this step is that of the gate, not the chain. In particular a confidence region and the largest trace-norm deviation from a fixed Pauli model in that region suffice. With history dependence one needs uniform conditional or joint system-memory bounds, or a separately justified stochastic trajectory model. Isolated one-gate tomography cannot certify arbitrary hidden memory or prove there is no crosstalk. A large allowance can make the certificate vacuous.

**Seed tests.** The required distributions are design specifications. Generate uniform nonzero binary Pauli labels and a uniform binary symplectic basis, the latter by iteratively choosing a uniform nonzero vector and a uniform symplectic partner in the remaining complement. All bases have the same selection probability. Random Pauli signs complete a uniform Clifford up to global phase. Check conjugations by binary tableau arithmetic, and audit the generation order, compilation, frame randomization and seed disclosure. A biased circuit generator within TV distance $\zeta$ of the entire prescribed draw costs at most an additional $\zeta$ exceptional probability when the conditional processing is unchanged.

## 5. Other circuit ensembles and sharpness

**An ensemble criterion.** Suppose an ideal ensemble has mean collision score $\mu_0$ and variance at most $V_0$. Suppose a reference behavior for each $C$ is a mixture $\int p_{C'}\,K(C,dC')$, where the stochastic kernel preserves the circuit law on average. Applying the same conditional Jensen argument gives (3) with $\mu_0,V_0$. More generally one needs only (5) for the two marginals. For instance a circuit with independent Haar gates on specified small supports permits arbitrary fixed local unitary faults multiplying any of the gates on the left. The same holds for any mixture of such arrays sampled independently of the ideal draws, even with temporal correlations. Haar invariance conditional on the array suffices. Fixed coherent overrotations of that form need not be Pauli errors. One still needs control of the **ideal** collision fluctuations. A finite ensemble permits direct evaluation. A pure output state 4-design gives $\mu_0=\mu$ and $V_0=4d^2(d-1)/[(d+1)^2(d+2)(d+3)]$ by the Haar moments of orders two and four. These moments follow from the Dirichlet law of squared amplitudes of a normalized complex Gaussian vector.

**Sharp constant.** Even exact collision concentration and a single stochastic local fault do not permit a smaller universal coefficient in (4). For $d\ge8$ choose $0<v\le1/2$, $a=\sqrt{(\mu-v^2)/3}$ and let $c_j$ equal $3a$ on one quarter of $d/2$ spectator labels and $-a$ on the rest. Define the two ideal laws with opposite signs of $v$ by
$$
d p_{j,b}=1+c_j+(-1)^b v,\qquad b\in\{0,1\}.
$$
These are nonnegative, since $a\le1-v$ by $\mu\le1$ and $v\le1/2$. They have mean rescaled intensity one and collision score $\mu$. Prepare the amplitudes by square roots. The exceptional quarter can be specified by two spectator bits, leaving other spectators uniform. Sample the two circuits equally. A final target-bit flip preserves the ensemble as a whole, takes each law to the other, and gives
$$
J(p)=J(q)=\mu,\qquad S(p,q)=\mu-2v^2,\qquad T(p,q)=v.
$$
Equality holds in (4). This is sharpness over the collision-controlled class, not a claim of equality for every randomization scheme.

### A matching score-only sample obstruction

Consider the broader class with $J(p)=J(q)=\mu$ exactly, $W_C$ bounded by an absolute constant, and an allowed mixture over fault histories. The argument for (13) with $\tau=0$ uses the direct collision bound in (4), hence needs $O(\varepsilon^{-4}\log(1/\delta))$ samples for a certificate at most $\varepsilon$ on ideal data. This order cannot be improved uniformly when one retains only the single-shot score values, even if the circuit, its ideal law and the allowed fault locations are known.

Take $d\ge8$, $0<v\le1/4$, $a=\sqrt{\mu/3}$, and $c_j$ as above with this new $a$. Use
$$
dp_{j,b}=1+c_j,\qquad dq_{j,b}=1+\alpha c_j+(-1)^b v,
\qquad \alpha=\sqrt{1-v^2/\mu}.
\tag{14}
$$
Both laws are normalized and positive, with the same stated collision score, since $\alpha^2\mu+v^2=\mu$. Their intensities are bounded by three and $W_C\le9$ in either direction. Since $(1-\alpha)3a\le2v^2\le v$, the sign split gives $T(p,q)=v/2$ whereas $S(p,q)=\alpha\mu$. Both preparations need only three active qubits and uniform spectators.

There is a **single internal Pauli** that exchanges them. For their real square-root kets on the three active qubits, the normalized sum and difference are orthogonal. Assign them eigenvalues $+1,-1$ and complete each eigenspace to dimension four. This involution swaps the two kets and is $D^\dagger Z_1 D$ for a fixed three-qubit unitary $D$. Append $D$ then $D^\dagger$ to either preparation, retaining that compiled boundary. Inserting $Z_1$ between them implements the swap. Use the two circuits equally to get an ensemble-preserving fault. Equivalently one can use the single circuit with ideal $p$ and the two specified allowable histories. No suffix concentration is needed for these examples.

For the circuit with ideal $p$, recording $dp_X-1$ gives only two values. Their higher-value probabilities without and with the fault are $(1+3a)/4$ and $(1+3\alpha a)/4$. Both stay away from zero and one, with difference $O(v^2)$. Their root affinity $\rho$ satisfies $1-\rho=O(v^4)$ by summing the two squared differences of square roots and dividing by two. A decision with both error probabilities at most $\delta\le1/8$ requires
$$
1-2\delta\le \mathrm{TV}(\text{two score streams})\le\sqrt{1-\rho^{2m}} .
$$
The second inequality follows by factoring the difference of probabilities into the difference and sum of their square roots and applying Cauchy–Schwarz. Consequently $m=\Omega(v^{-4}\log(1/\delta))$ as $v\downarrow0$. Set $v=4\varepsilon$. A bound valid with probability $1-\delta$ under the fault and at most $\varepsilon$ with probability $1-\delta$ under ideal sampling would supply just such a decision. For a two-point ensemble no exceptional fraction smaller than $1/2$ can drop the tested point under either hypothesis. This is a lower bound for the **score data**. Keeping the raw strings and consulting other observables can distinguish this particular fault much faster.

## 6. Exact finite-history certificate for a fixed circuit

Fix any finite list of physically permitted output laws $q_1,\dots,q_h$, for example propagation of specified Pauli histories through the actual circuit. One may include faults at every gate or restrict the list using calibration. Suppose $q_0$ may be any convex mixture of these laws. No random-circuit exception is required. Let $s_j=S(p,q_j)$ and $I=[l,u]$ be a confidence interval for $S(p,q_0)$, possibly one-sided. Equation (2) yields $l=L$ with $u=+\infty$. For a two-sided interval use the ordinary empirical XEB with a range bound and a two-sided Hoeffding allowance including calibration.

Make the following list.

1. Include every $q_j$ with $s_j\in I$.
2. For every $s_i<s_j$ and every finite endpoint $b$ of $I$ in $[s_i,s_j]$, include
   $$
   \frac{s_j-b}{s_j-s_i}q_i+\frac{b-s_i}{s_j-s_i}q_j.
   $$

The maximum of $T(p,\cdot)$ over this list is the **smallest valid upper bound using just the list and score interval** for the reference law. Add $\tau$ and cap at one for the actual law. If the list is empty the data and the model are inconsistent at that confidence. Indeed the weight polytope is a simplex intersected with a slab. With three positive entries one can move in both directions preserving mass and score. A point supported on two entries is extreme only at a score boundary with distinct scores. Total variation is convex, so its maximum is attained among these vertices. Every retained vertex gives an allowed behavior. This also gives an exact criterion for when a chosen TV tolerance is certified in the stated finite model. Counting arbitrary histories is generally costly. If calibration enforces extra constraints on their joint weights, the unrestricted mixture bound remains sufficient and may lose sharpness.

## 7. A local countertest

Even a single coherent fault can destroy a model-free interpretation. Prepare $|+\rangle\otimes|0\rangle$ and append any number of uniform independent spectator qubits. An unintended Hadamard on the first qubit gives $|0\rangle\otimes|0\rangle$ there. The ideal score and the faulty cross score both equal one, while TV equals $1/2$. In fact the measured ideal probability per shot is the same constant in both cases. More shots of the score cannot fix this. The faulty collision score is three. The failure pinpoints the missing control in (4).

Thus a score can certify the specified output distribution under explicit conditions, including local faults occurring throughout the compiled suffix. It does not certify arbitrary unmodeled devices, the fidelity of an underlying quantum state, computational hardness, or a different circuit.
