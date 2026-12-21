# Finite crossing laws can cost arbitrarily little even when the full timing law has a positive sharp cost

Denis Titov · Independent researcher · Physics Commons PC-677 · Partial result

## 1. The inverse problem and the separation

Use natural logarithms. Write $\Theta$ for the physical involution of the microscopic state and $P^\dagger$ for the stationary law obtained by applying $\Theta$ and reversing the direction of time. The cost is
$$
\sigma=\lim_{T\to\infty} T^{-1}D(P_{[0,T]}\Vert P^\dagger_{[0,T]}).
$$
The position $x$ is even. The detector records **all** crossings of two fixed levels of $x$, without changing the state. It may report the level and direction as well as the time. Reversal flips crossing directions, reverses the order of events and carries each elapsed time with its two endpoints. Even the unlabelled event times will suffice for the positive full-record bound below. There is no designation of a last exit from an interval based on a future observation.

Use stationary, ergodic, finite-dimensional continuous-path diffusions. Allow smooth degenerate noise, odd hidden coordinates, stationary laws asymmetric under $\Theta$, and no common bound on dimension or relaxation time. The witnesses are autonomous, with no external time protocol. They do not require a random conserved sign. The full-record lower bound itself only requires a reversal-compatible observation. The comparison is over models with the specified observation law, not over changes to time reversal for a given model.

**Theorem 1.** Fix $u\ne0$ and $0<r<1$. For the single stationary crossing law defined in Section 2 put
$$
 C=129/64,\qquad d=2u^2,\qquad c=2u^2(1-r)/(1+r).
$$
Here $C$ is the mean duration of a cycle of four crossings.

1. A single visit already has observable forward/reverse KL divergence $d$. The observed sequence has memory. Nevertheless for **each finite depth** the compatible infimum of $\sigma$ is **zero**. The data include absolute intensities and the exact joint laws of all consecutive durations, with no upper cutoff on waiting times, through the given depth. The same conclusion holds for full continuous visible position paths on any prescribed bounded time horizon. Any finite collection of these requirements may be imposed together.
2. For the **complete** stationary timed record the compatible infimum is **$c/C>0$**, attained by one explicit diffusion. The same value holds with anonymous crossings and with any finite refinement of the two levels retaining their identities. For anonymous crossings the record means the stationary point process of all hits of the two original levels.
3. Adding arbitrarily fine positional levels does not change the zero finite-depth infimum, even for all finite level sets refining the detector simultaneously at a common bounded depth. Depth counts successive events in the refined record. This distinguishes spatial resolution from an unbounded observation history.

The target stays fixed. The diffusion minimizing approximately at a given finite depth can depend on depth. In particular this is a strict difference between the limit of infima and the infimum for the whole consistent family of data. Section 6 gives an additional sharp formula when a bound on microscopic reversal asymmetry during one visit is available.

## 2. A record with continuous waiting times

Index cycles by $i\in\mathbb Z$ under the law seen at cycle starts, weighting each start equally (the event or Palm law). Take four mutually independent stationary real Gaussian sequences $Y,Z,H,J$ with unit variances. The mean of $Y$ is $u$, with covariance $r^{|i-j|}$. Each other sequence has mean zero and covariance $e^{-|i-j|}$. These are stationary Gaussian autoregressions. Let
$$
 a=1/32,\quad b=7/16,\quad l=b-a=13/32,\quad
 F(y)=(1+\tanh y)/2,\quad G(z)=F(z)/64,\quad T_i=e^{Z_i-1/2}.
$$
For each cycle use the four successive time gaps
$$
 L_i=l+T_i F(Y_i),\quad I_i=2a+G(H_i),\quad
 R_i=l+T_i F(-Y_i),\quad O_i=1-2b+G(J_i).                       \tag{1}
$$
A visit consists of $L_i,I_i,R_i$, with $O_i$ the gap to the next visit. Its four events are an upward crossing of the outer level, an upward crossing of the inner level, a downward crossing of the inner level, then a downward crossing of the outer level. The mean cycle length is $C$, since the sum is $1+T_i+G(H_i)+G(J_i)$. Both this sum and the visit duration are independent of the entire sequence $Y$. The absolute crossing intensity is $4/C$.

The stationary physical-time law weights the block of cycles by the length of cycle zero divided by $C$ and places the origin uniformly in that cycle. Equivalently average each functional over time within cycle zero before dividing by $C$. Translation invariance follows by partition into successive cycles and shift invariance of their sequence. Ergodicity follows because an invariant event is constant along a cycle and gives an invariant event at cycle starts.

There is no singular code using exact equalities of adjacent times. $I$ lies between $4/64$ and $5/64$, $O$ between $8/64$ and $9/64$, and $L,R>26/64$ have unbounded support. Each finite list of full cycles has a density on its open support by the smooth inverse, in particular
$$
 Y_i=\tfrac12\log((L_i-l)/(R_i-l)),\qquad T_i=L_i+R_i-2l.
$$
The short middle gap identifies its flanks even without labels. This is not a renewal or first-order semi-Markov law on the crossing labels. For instance the next $I$ at a given labelled phase depends on the previous $I$ through $H$, recoverable from that earlier gap. Likewise the next decoded $Y$ depends on the preceding one.

Reversing a visit swaps its flanks. The outer gaps shift by one index on reversal, immaterial by independence and stationary reversibility of $J$. The even sequences contribute no KL. The decoded $m$-visit vector changes mean from $u{\bf1}$ to $-u{\bf1}$ with covariance unchanged. The visit string includes the $m-1$ intervening outer gaps. Its KL is
$$
 D_m=d+(m-1)c.                                                \tag{2}
$$
Indeed the first scalar contributes $2u^2$. Each conditional Gaussian transition has variance $1-r^2$ and a forward/reverse mean difference $2u(1-r)$ at the same preceding value. Equation (2) follows by the chain rule.

## 3. Realizing a random clock as a spatial diffusion

Use a phase $\theta$ modulo one, increasing at unit speed in **operational** time $s$. The physical coordinate is $x=\cos(2\pi\theta)$, with levels $\cos(2\pi b)$ and $\cos(2\pi a)$. The phase reverses by $\theta\mapsto-\theta$. Equivalently its cosine is even and sine odd on a unit circle. The four hits at $-b,-a,a,b$ are transverse, and the successive arcs are denoted $L,I,R,O$ as in (1). Use the lift from $-b$ to $1-b$. A first hit of the union after leaving a crossing is exactly the next indicated event. There are no instantaneous recrossings.

On each arc $A$ choose a smooth nonnegative bump $k_A$ compactly supported inside it and of integral one. Reflect $k_L$ to get $k_R$ and take $k_I,k_O$ symmetric under phase reversal. Use the **same** functions in all models. Change physical time by
$$
 dt=W\,ds,\quad W=1+k_L T F(Y)+k_R T F(-Y)+k_I G(H)+k_O G(J),   \tag{3}
$$
where $T=\exp(Z-1/2)$ in this formula. The scalar readout $Y$ is odd, and $Z,H,J$ are even. Thus $W\ge1$ is invariant under the full involution. The functions of the hidden variables in each active bump are constant on that arc.

Here are the dynamics enforcing this last property. In $O$, update $Y$'s hidden vector as specified below, and update $Z,H$ by independent unit-time standard stationary Ornstein–Uhlenbeck transitions. In $I$ update $J$ by such a transition. Otherwise freeze each variable. A unit transition parameter $s'$ on an arc is obtained by integrating the square of a smooth symmetric compactly supported bump normalized to integral of its square one. Thus $s'$ goes from 0 to 1 and reflects to $1-s'$. For a unit stationary OU use $dV=-V\,ds'+\sqrt2\,dB_{s'}$. In operational time multiply drifts by $ds'/ds$ and Brownian coefficients by its smooth square root.

The resulting time-homogeneous operational generator $\mathcal L$ includes the phase drift. In physical time the generator is $\mathcal L/W$, realized by dividing each drift by $W$ and each Brownian coefficient by $\sqrt W$. The coefficients are smooth, with the phase gates flat at the joins. This is a diffusion on a circle times Euclidean space. It is nonexplosive by the explicit operational construction and $W\ge1$. The angle is a state coordinate. Its physical angular speed changes randomly.

At the section $-b$, the hidden-vector transition from cycle to cycle is a product of strict Gaussian contractions with nondegenerate innovations, including the constructions of Sections 4 and 5. This gives the stationary ergodic section chain. Independent conditional diffusion bridges extend it to an ergodic sequence of cycles (equivalently use two-sided independent Brownian drivers and the contracting recursion). Inside each cycle the clock produces (1) exactly. Weighting the operational invariant law by $W/C$ gives physical-time stationarity, also seen by integrating $(\mathcal L/W)f$ against that law. The length weighting described in Section 2 gives the same construction. There is no accumulation of crossings. The physical-time stationary law is ergodic by the same cycle argument.

### Reversal cost through the time change

Reversal in physical time uses the reversed operational process with the same clock. Indeed operational stationary segments traversed backwards under the involution acquire the same elapsed physical times by (3), including the occupation weight at the origin. Equivalently, taking the stationary adjoint of $\mathcal L/W$ in the measure $W\,d\pi/C$ gives $\mathcal L^*/W$ for operational invariant law $\pi$, before applying the involution. The symmetric updates of $Z,H,J$ are reversible. In particular their random durations incur no extra drift cost.

For the active Gaussian coordinates the conditional forward and reversed drifts differ by deterministic shifts in transition time, with identical covariance $2\lambda\,\mathrm{Id}\,ds'$ for a block with damping $\lambda$. The log likelihood has mean contribution $|\Delta b|^2\,ds'/(4\lambda)$ by the Gaussian drift change formula. The shifts below, the transition speeds and $1/W$ are bounded in each model on any bounded horizon, so the exponential martingale condition holds. In frozen directions both drifts agree. The initial divergence is finite, since the conditional Gaussian means differ by bounded shifts, with the common weight $W$ having finite Gaussian moments. Stationary integration cancels $W$ in the cost per physical time: integrate the operational cost over one phase revolution and divide by $C$. No factor depending on a randomly selected inverse cycle length is needed.

## 4. Full history and attainment

**Lower bound.** In a physical window of length $t$ extract every visit whose four events are all present. For the anonymous record take all complete triples of consecutive gaps with middle gap in the $I$ range and both flanks long. Keep the count $N_t$ and the ordered decoded $Y$ values. This rule commutes with reversal if the order is reversed and the signs flipped. At stationary time the cycle containing the origin is length biased, but the bias, the offset within the cycle, the selected starting index and $N_t$ all depend only on the even sequences and auxiliary uniform offset. In particular the selected visits are consecutive and their values conditional on the count have the original Gaussian block law. By stationarity of visit starts,
$$
 \mathbb E N_t=C^{-1}\mathbb E_{\rm start}(t-L-I-R)_+,\qquad
 \mathbb E N_t/t\longrightarrow 1/C .
$$
This follows by integrating the indicator that a start at $s\in[0,t]$ ends by $t$. With $D_0=0$, data processing gives a window KL at least $\mathbb E D_{N_t}$. Dividing by $t$ and applying (2) gives $c/C$ for a lower bound on the microscopic rate of **any** compatible realization. This step uses no Markov property of the observations.

**Attaining diffusion.** In the transition across $O$ use $\lambda=-\log r$ and
$$
 g(s')=u\,\frac{\cosh(\lambda(s'-1/2))}{\cosh(\lambda/2)},\qquad
 dY=[g'(s')-\lambda(Y-g(s'))]\,ds'+\sqrt{2\lambda}\,dB_{s'} .
$$
The end means are both $u$. Centering by $g$ leaves stationary OU noise. This gives precisely the section law of $Y$ in Section 2. Its physical reversal in transition time has mean $-g(1-s')=-g(s')$ and identical centered noise. Consequently $\Delta b=2(g'+\lambda g)$. The cost per cycle is
$$
 \int_0^1 (g'+\lambda g)^2/\lambda\,ds'
 = [gg'/\lambda+g^2]_0^1
 = 2u^2\tanh(\lambda/2)=c.                                  \tag{4}
$$
Here $g''=\lambda^2g$. Section 3 converts (4) to $c/C$, proving sharpness. In particular, simply holding the mean constant throughout the transition would have cost $\lambda u^2$ per cycle, strictly more. The equality fixes a genuine issue with that simpler construction.

## 5. Matching every finite depth at arbitrarily small cost

The following finite interpolation also applies beyond the particular covariance in Theorem 1.

**Lemma.** Let $G$ be any real strictly positive definite $m$ by $m$ Toeplitz covariance matrix with unit diagonal, and give the corresponding Gaussian block constant mean $u$. For all sufficiently small $\epsilon>0$, a stationary sequence of odd linear readouts of a finite-dimensional OU transition has exactly this block law. Its conditional path-reversal cost per transition is
$$
 \epsilon u^2 S_\epsilon,\qquad
 S_\epsilon={\bf1}^{\mathsf T}G_\epsilon^{-1}{\bf1},\qquad
 (G_\epsilon)_{ij}=e^{\epsilon|i-j|}G_{ij}.                    \tag{5}
$$
The reversal divergence of the full hidden state at a readout is $2u^2 S_\epsilon$. The required dimension is bounded at fixed $m$ uniformly as $\epsilon$ decreases.

**Proof.** By continuity $G_\epsilon$ is positive definite. Choose a basis $v_0,\ldots,v_{m-1}$ with this Gram matrix, and let $h$ satisfy $\langle v_i,h\rangle=1$ for all $i$, so $\|h\|^2=S_\epsilon$. Sending $v_i$ to $v_{i+1}$ for $0\le i<m-1$ and fixing $h$ preserves their joint Gram matrix. Even in the presence of a linear dependence this gives a well-defined isometry on the span, extendible to an orthogonal map $Q$ of the whole space. The orbit of $v_0$ spans, so any invariant vector has constant inner product with each $v_i$ and hence is a multiple of $h$. The squared projection of $v_0$ on that axis is $1/S_\epsilon$.

Write $Q$ as its fixed axis and planar rotations, adjoining a spare coordinate for a $-1$ direction if necessary (rotation by $\pi$). Orient the fixed axis along $h$ and choose the first coordinate of each plane along the projection of $v_0$ when nonzero. Let $\Omega$ generate these rotations in one unit of time and vanish on the fixed axis. With $A$ the orthogonal involution negating the fixed axis and the first coordinate of each plane, $A\Omega A=-\Omega$ and $A v_0=-v_0$. The output coordinate can be made the same first odd coordinate in every model by an orthogonal change within the odd subspace. Unused coordinates can be padded with centered reversible modes.

On the transition interval use a vector $U$ with stationary mean $\mu=u h$ (extended by zero) and identity covariance:
$$
 dU=(-\epsilon\,\mathrm{Id}+\Omega)(U-\mu)\,ds'
       +\sqrt{2\epsilon}\,dB_{s'},\qquad Y=v_0^{\mathsf T}U .
$$
The centered transition is $e^{-\epsilon}Q$ with fresh covariance $(1-e^{-2\epsilon})\,\mathrm{Id}$. The output mean is $u$ and at lag $0\le k<m$ its covariance is $e^{-\epsilon k}\langle v_0,Q^k v_0\rangle=G_{0k}$. This proves equality in law, since all the outputs are jointly Gaussian. Ordinary reversal transposes the centered drift and the involution restores it, changing the mean to $-\mu$. Thus the drift difference is $2\epsilon\mu$ and the stationary state KL is $2\|\mu\|^2$. This proves (5), including the case $m=1$. $\square$

For (1) use $G_{ij}=r^{|i-j|}$, so $p=r e^\epsilon<1$ suffices. The AR innovation formula, or the tridiagonal inverse, gives
$$
 S_\epsilon=1+(m-1)(1-p)/(1+p).                              \tag{6}
$$
Put the lemma's transition in $O$ with the same phase gates as before. This matches the entire $m$-cycle vector of (1) exactly, including all times and all intervening gaps. The cost per unit time is $\epsilon u^2 S_\epsilon/C\to0$. Each $\epsilon>0$ has a contracting transition and nonzero entropy production. Setting $\epsilon=0$ and claiming ergodicity would be invalid.

### Why zero is only an infimum for asymmetric data

Whenever the matched data include the asymmetric one-visit law, no ergodic Markov realization with a well-defined zero rate can attain zero. Indeed, for stationary time-homogeneous Markov path laws $P,P^\dagger$, the chain rule on $n$ consecutive unit intervals gives
$$
 D(P_{[0,n]}\Vert P^\dagger_{[0,n]})
 =D(P_0\Vert P^\dagger_0)+n\,\mathbb E_{P_0}D(P_{[0,1]}(\cdot\mid X_0)\Vert P^\dagger_{[0,1]}(\cdot\mid X_0)),
$$
where $X_0$ here denotes the entire microscopic state. Zero rate requires finite initial divergence and a zero second term. This bounds the divergence on the whole one-sided path space by the initial divergence, by increase of the window sigma fields. But distinct stationary ergodic laws are mutually singular: take time averages of a bounded cylinder observable with different means. The two laws would therefore have to agree, contradicting (2) at $m=1$. This also rules out a zero-rate minimizer in (8) whenever its right hand side is zero.

### From cycles to random exits, finite time and refinements

A word of $k$ successive crossings or gaps intersects at most $k+2$ cycles. Event intensity and the event-phase weights agree because each cycle has the same number of crossings and the same mean length. More explicitly, its intensity measure is the sum over allowed start phases of the corresponding block probabilities divided by $C$. This preserves timing densities on their entire supports, including arbitrarily long transitions. At fixed physical time horizon $t$ at most $\lceil t\rceil+2$ cycles intersect the window, since each cycle lasts at least one. The stationary origin construction weights by a function of the cycle already in that list. Within a cycle the full visible path is determined by (1) and the fixed bump functions through (3), by inverting a strictly increasing time change. Thus the whole finite visible path law agrees as well.

Add any finite set of distinct levels in $(-1,1)$, retaining the two original ones. Each is crossed twice per cycle at deterministic phases with the random times prescribed by (3). The same cycle bound suffices for depth $k$, independently of how many levels are added. For a full labelled record one can project to the original levels, and (4) still attains the lower bound. This proves part 3 even along nested grids of mesh tending to zero. The assertion for a refined record at bounded depth does not impose the joint law of an unbounded number of disjoint time windows.

## 6. A general bound with a microscopic boundary term, and its sharpness

Here is one way to specify exactly what additional information changes the finite-depth answer. It is extra microscopic information, generally unavailable from the crossing times alone.

Suppose visits are disjoint, locally finite, of positive finite intensity $1/C$, and reversal takes visits to visits, exchanging entry and exit. Count a visit with equal weight per entry, including both endpoint states when considering a microscopic visit. Write $B$ for the KL of the law of one **entire microscopic visit** relative to its physical reverse. Let $D_m^{\rm obs}$ be the KL for $m$ successive observed visits including the intervening gaps, against the reversed law. Use observations measurable on these segments and commuting with reversal.

Assume stationary strong Markov forward and reversed dynamics with finite initial divergence, transverse stopping sections identifiable from the state (or the state with crossing orientation), and a nonnegative conditional likelihood cost density $f$ with stationary mean $\sigma$. Require that, from the post-exit states of interest, conditional path KL up to bounded stopping times is at most the forward expectation of the integral of $f$. This holds in particular for drift changes with the same noise, a drift difference in its range and valid stopped Girsanov likelihoods, with $f$ half the squared minimal Brownian shift. Require these properties at the hitting states themselves. They need not follow merely from a statement almost everywhere under the stationary volume measure.

Then without a memory bound on the sensor record,
$$
 D_m^{\rm obs}\ \le\ B+(m-1) C \sigma .                       \tag{7}
$$

To see this, choose the first visit by entry under each of the two stationary laws. The reversed law's entry corresponds to an exit under the original law. Pairing each entry with its exit preserves event weights, so the reversed microscopic first-visit distribution is exactly the image of the forward one under reversal. For $m$ visits the corresponding assertion follows by shifting the starting visit index by $m-1$ in the stationary event sequence. These are event-weighted laws, with no extra duration factor. Conditional on the first visit, use the two strong Markov laws from the exit state up to the $(m-1)$-st subsequent exit. The conditional inequality extends to that stopping time by truncation at increasing deterministic times, using increasing stopped sigma fields and monotone convergence. The chain rule therefore bounds the microscopic divergence by $B$ plus the expected cost integral over those $m-1$ exit-to-exit segments. Each segment contributes $C\sigma$ in expectation: partition the real line by successive exits, assign $f(t)\,dt$ to the preceding exit, and average per unit time. By stationarity and Tonelli this gives the exit intensity times its mean assigned integral, equal to $\mathbb E f(0)$. We assume bi-infinite visits almost surely, as in the ergodic positive-intensity case. Data processing now gives (7).

**Theorem 2.** Give the observed data of $m\ge2$ visits in (1), including the intervening gaps and the known intensity. Impose the a priori cap $B\le b_*$ for the above class. For $b_*<d$ there is no compatible realization. For $b_*\ge d$ the sharp infimum is
$$
 \boxed{\displaystyle
 \inf \sigma=\frac{[d+(m-1)c-b_*]_+}{(m-1) C}.}                \tag{8}
$$

The lower bound and infeasibility follow from (2), (7) and the one-visit data. To prove sharpness, during a visit the odd readout vector is frozen, with all its state information included in $B$. The other independent coordinates are reversible, with the $J$ update symmetric in $I$. The elapsed-time change is invertible on the microscopic visit and commutes with reversal. Thus the entire microscopic visit KL is exactly that of the frozen odd and even Gaussian readout vector against its involution, with no length bias. The full-history witness has $B=d$. The slow witness has $B=2u^2 S_\epsilon\le D_m$ by (6). Both satisfy the hypotheses of (7) by the bounded Brownian shifts of Section 3 and their smooth transverse crossings.

For $d\le b_*\le D_m$ put $\alpha=(b_*-d)/(D_m-d)$. Run independent copies of the slow and full-history Gaussian mechanisms in the same transition arc, giving them means scaled by $\sqrt\alpha$ and $\sqrt{1-\alpha}$, respectively. Use their scalar outputs with those same coefficients in a **single** readout $Y$. Its $m$-block mean and covariance are precisely the required ones. In operational time the independent Gaussian costs add and the common time change still has divisor $C$. Hence
$$
 B=\alpha\,2u^2S_\epsilon+(1-\alpha)d\le b_*,\qquad
 C\sigma=\alpha\,\epsilon u^2 S_\epsilon+(1-\alpha)c .
$$
Taking $\epsilon\downarrow0$ proves (8). For $b_*\ge D_m$ use only the slow mechanism. The role of $B$ is essential: along arbitrarily low-cost exact matches the one-visit microscopic KL must approach at least $D_m$, and our sequence tends to exactly that value. A cap on the observable one-visit KL or on a single entry state would be a different hypothesis.

For fixed finite $b_*\ge d$, the shortfall of (8) from the complete-record value is exactly $\min\{c,(b_*-d)/(m-1)\}/C$. Without a uniform cap it stays $c/C$ at every finite depth. The cost of ignoring the boundary therefore depends essentially on the allowed microscopic class.
