# A loss obstruction, an exactly classicality-preserving test and two recycling bounds

We use the definitions of [PC-90335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90335). In particular passive linear optics acts on the column of annihilators by a unitary matrix. Mere conservation of total photon number by a possibly nonlinear interaction would be a different model. Measurements on the modes being destroyed may be arbitrary. All rates below include the failure branches. Logs are natural.

## Results

* **(c)** There is a single-mode pair of mean photon numbers $1/2$ and $2$ with
$$
 R_{\rm LO}=0,\qquad R_{\rm CP}\ge \frac{1-\log 2}{2\log 3}>0.
$$
* **(a)** For one photon to two photons,
$$
 \frac13\le R_{\rm LO}\le\frac12 .
$$
* **(b)** Write $x=\alpha^2>0$, $t=\tanh x$. For the even cat at $\alpha$ to the even cat at $\sqrt2\alpha$,
$$
 \max\left\{\frac{t^2}4,\frac{(1+t^2)(1-\operatorname{sech}x)}{6+\operatorname{sech}(2x)}\right\}
 \le R_{\rm LO}\le\frac{1+t^2}4 .
$$
The first lower bound in the maximum is from Ferrari et al. The new bounds give liminf at least $1/3$ and limsup at most $1/2$ at high amplitude. We do not assume the limit exists. Only the existential question (c) is answered completely.

### Classical mixtures

In finite mode number every state in the specified closed hull is a probability mixture of coherent states. Indeed approximate it in trace norm by finite mixtures. The probability of total photon number above $K$ tends uniformly to zero in this sequence as $K$ increases (first use trace convergence, then deal with the finite prefix). For amplitudes with squared norm above $2K$ the Poisson tail above $K$ is bounded below by $1/2$ for large $K$, by the variance bound. This gives tightness of the amplitude laws. Extract a weakly convergent subsequence and test bounded continuous matrix elements of the coherent projectors. The resulting integral has the required state as barycenter. Conversely such integrals belong to the closed hull by approximation. No moment bound on these mixing laws is imposed.

## 1. A strict rate gap

Take
$$
 \rho=(|0\rangle\langle0|+|1\rangle\langle1|)/2,\quad
 G(dz)=\pi^{-1} e^{-|z|^2}d^2z,\quad
 \theta=\int |z\rangle\langle z|\,G(dz),\quad
 \sigma=2\theta-|0\rangle\langle0|.
$$
Angular integration and the elementary Gamma integral give $\theta_{jj}=2^{-j-1}$ with all off-diagonals zero. Hence $\sigma$ has probabilities $2^{-j}$ for $j\ge1$ and no vacuum. Its parity expectation is $-1/3$. Coherent-state parity is $e^{-2|z|^2}$, so $\sigma$ is nonclassical.

### Passive obstruction

Write $\mathcal L$ for vacuum pure loss of transmissivity $1/2$ applied independently to each mode. The source is $\mathcal L(|1\rangle\langle1|)$. The class of outputs of uniform loss is stable under the allowed operations, as in the optical efficiency argument of Berry and Lvovsky. Here are details of the adaptive step.

A classical ancilla can be supplied before loss by scaling each coherent amplitude by $\sqrt2$. Equal losses commute with a passive interferometer because mixing all vacuum environment inputs by the same matrix leaves their joint state invariant. For a discarded subsystem with POVM effect $H$, evaluating it after loss is equivalent to applying $\mathcal L^*(H)$ on that subsystem before loss, with loss still acting on the untouched subsystem. This identity holds for the unnormalized retained state by testing every retained observable. The adjoint is unital and positive. Thus it transforms the whole POVM with the same outcome probabilities. This works also for outcome sets and conditional feed-forward. Discarding and averaging histories preserve the representation.

After such loss the parity of any one output mode is nonnegative. Given $j$ input photons the parity average is $(1-2/2)^j$ with the vacuum value one, and off-diagonal entries do not contribute. Testing parity on just the first output therefore bounds the trace norm error below by $1/3$ for every nonempty output. The same bound holds for limits of the protocols.

### A deterministic classicality-preserving construction

On $k$ inputs measure the projector onto number strings of zeros and ones with at least $(1/2-\epsilon)k$ ones, and its complement. Under $\rho^{\otimes k}$ the first outcome has probability tending to one for fixed $\epsilon>0$. For a coherent vector the photon counts are independent Poisson variables of means $\lambda_i$. Weight every allowed word by $2^{\#1}$. The probability $p$ of the first outcome satisfies
$$
 p\le 2^{-(1/2-\epsilon)k}\prod_i e^{-\lambda_i}(1+2\lambda_i)
 \le e^{-k[(1-\log2)/2-\epsilon\log2]},
$$
since the scalar maximum is at $1/2$. This bound holds for every classical input including correlated mixtures.

Let $m=\lfloor rk\rfloor>0$. The signed measure $\nu=2G-\delta_0$ represents $\sigma$. In $\nu^{\otimes m}$ the terms with different sets of zero coordinates are mutually singular. Its total variation is $3^m$, mass one and negative mass $M=(3^m-1)/2$. On the first outcome prepare $\sigma^{\otimes m}$. Otherwise prepare the coherent mixture of the normalized negative part of $\nu^{\otimes m}$. This is an ordinary channel on every input. For classical inputs its output has a positive representing measure whenever
$$
 (1-p)/M-p\ge0,\qquad\text{i.e.}\qquad p\le 2/(3^m+1).
$$
For any $0<r<(1-\log2)/(2\log3)$ choose $\epsilon>0$ with $r\log3<(1-\log2)/2-\epsilon\log2$. The test guarantees the displayed inequality since $3^{-m}\le2/(3^m+1)$. For empty output just trace out. On true inputs the error is at most twice the second-outcome probability. This proves the claimed rate without postselection or an asymptotic relaxation of classicality preservation.

## 2. An asymptotic converse for pure targets

For finite-energy states let
$$
 V(\omega)=\sum_j\min_{b\in\mathbb C}\operatorname{Tr}[(a_j-b)^\dagger(a_j-b)\omega]
 =\sum_j(\langle N_j\rangle-|\langle a_j\rangle|^2).
$$
This is the centered photon version of the total quadrature fluctuation bound of Yadin et al. The following marginal argument handles trace norm approximation with no output energy constraint.

Track a refined history including the coherent components of every classical supply. Given the physical outcomes the later operations are unchanged by this refinement. Equivalently one can take conditional mixtures in each branch. The mixing law can be chosen measurably, since the barycenter map from probability laws is continuous into trace norm (tightness and uniform approximation on compact sets) and injective by the Fourier transform of coherent-state overlaps with the mixture, a Gaussian convolution. Its inverse on the image is Borel by the Borel injection theorem. As usual outcome spaces for classical records can be taken standard Borel.

In each refined branch adding coherent modes costs zero, and passive mixing preserves $V$ by the matrix action. It is a sum over single-mode marginals, each nonnegative and concave as an infimum of linear expectations. For a destructive measurement the average state of the retained modes is the previous marginal. Hence the conditional average of $V$ does not increase, even for a continuous POVM (use the former minimizers for every outcome). Energies are finite almost surely at each finite step given the earlier refined history, by finiteness of each added coherent amplitude and conservation followed by discarding. Unconditional mean energy need not be finite. Induction gives an expected terminal sum bounded by $k V(\rho_{\rm in})$. An almost surely terminating protocol also obeys this by stopping and Fatou.

For a fixed single-mode pure target $P$ and finite-energy $\omega$, $V(\omega)$ equals the expectation on $\omega\otimes\omega$ of the number operator of the difference mode $(a_1-a_2)/\sqrt2$. Cap that positive operator at a finite $K$ to obtain a bounded observable $T_K$. For each output marginal $\omega$ conditional on the refined history,
$$
 V(\omega)\ge\operatorname{Tr} T_K(P\otimes P)-2K\|\omega-P\|_1 .
$$
If the deterministic global error is $\delta_k$, each unconditional marginal has overlap loss at most $\delta_k$ against $P$. The conditional norm error averaged over histories is thus at most $2\sqrt{\delta_k}$ by the pure-state trace distance bound and Jensen. Consequently
$$
 kV(\rho_{\rm in})\ge m\big(\operatorname{Tr} T_K(P\otimes P)-4K\sqrt{\delta_k}\big).
$$
First take $k\to\infty$ at fixed $K$, then $K\to\infty$. This proves $rV(P)\le V(\rho_{\rm in})$, including protocols approximated arbitrarily well in trace norm. The Fock values are 1 and 2. For even cats the means of $a$ vanish by parity and the photon means are $x\tanh x$ and $2x\tanh(2x)$ by the coherent overlaps. Their ratio is $(1+t^2)/4$.

## 3. Converting reusable outcomes into deterministic rates

Suppose two independent inputs of the same type $i$ produce one exact target with probability $p_i$ or one reusable input of type $j$ with probability $r_{ij}$, all listed alternatives disjoint. Discard the other outcomes. For finitely many types put
$$
 y^{(0)}=0,\qquad y^{(h+1)}=(p+r y^{(h)})/2 .
$$
For any fixed depth $h$, in each round pair the available inputs within their type, discarding at most one per type. The retained exact states are products conditional on the histories. Given the counts, pair outcomes are independent within that round. The counts divided by the initial block length differ from the corresponding conditional means divided by that length by $o(1)$ in probability (each variance is at most the initial length). Induction for finitely many rounds shows the output fraction tends in probability to $y_i^{(h)}$ from initial type $i$. For any strictly smaller positive rate discard excess or prepare a full vacuum block on shortage. Its error is bounded by twice the shortage probability. The recursion contracts by at most $1/2$ in maximum norm. Thus the fixed point is a lower bound on the supremal rate.

### Fock protocol

A balanced splitter sends two single photons to $(|2,0\rangle-|0,2\rangle)/\sqrt2$ up to phases. Split port two uniformly into $M$ taps with vacuum ancillas. Count destructively in order until a positive count or exhaustion. All zero has probability $1/2$ and leaves the first port in the target. A first positive count equal to one leaves a single photon in a known superposition of unmeasured taps, passively combinable into one mode. Given two photons in port two the probability of two in the same tap is $1/M$ by the multinomial law. Thus $p=1/2$, $r=(1-1/M)/2$. The yield tends to $1/3$ by taking the supremum over finite $M$ after the block argument.

### Cat protocol

Write $B_z=|z\rangle+|-z\rangle$, $s=e^{-2x}$, $\beta=\sqrt2\alpha$. The types are normalized cats of parity $e=\pm1$ at amplitude $\alpha$. Two of the same type on a balanced splitter give
$$
 (B_\beta|0\rangle+e|0\rangle B_\beta)/(2(1+es)).
$$
Split the second port evenly into tap and reserve. Its bright vector $B_\beta$ becomes
$(1+s)|+,+\rangle+(1-s)|-,-\rangle$ in the normalized parity basis at $\alpha$. Vacuum stays vacuum. The squared overlap of vacuum with a normalized even cat at amplitude $z$ is $\operatorname{sech}(z^2)$.

Measure the tap destructively in the even and odd cat directions and the direction of vacuum projected orthogonally off the even cat, completed on the complement. The last named direction kills the bright vector on that side, leaving the target in port one. Odd kills the vacuum term, leaving an odd source cat in reserve. On even, test port one destructively for the complement of $B_\beta$. On passing, just the bright second term survives and leaves an even cat in reserve. All other outcomes may be discarded. Squaring the surviving amplitudes gives
$$
 p_e=\frac{(1+s^2)(1-\operatorname{sech}x)}{2(1+es)^2},\quad
 r_{e,-}=\frac{(1-s)^2}{4(1+es)^2},\qquad
 r_{e,+}=\frac{(1+s)^2(1-\operatorname{sech}(2x))}{4(1+es)^2}.
$$
The two rows differ by the factor $t^{-2}$. Hence $y_-=y_+/t^2$ and $2y_+=p_++(2-\operatorname{sech}(2x))y_+/4$, giving the stated lower bound. No parity conversion is assumed free. All ancillary input modes in these two constructions are vacuum.
