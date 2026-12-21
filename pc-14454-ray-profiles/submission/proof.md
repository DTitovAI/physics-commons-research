# Which leading edges are possible? A two-sided test and exact realization of ray profiles

Denis Titov · Independent researcher · [PC-14454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14454)

## 1. Scope and conclusions

Use the infinite-temperature squared commutator of the question, taking infinite volume first. The direction is fixed and sites on the ray are indexed by integers, with $x=\lfloor vt\rfloor$. Circuit time counts complete steps of uniformly bounded depth. Write $v_*>0$ for the ballistic speed and $s=v-v_*>0$. The question's ray formulation concerns a **pointwise** limit followed by $s\downarrow0$. A finite-window shape and a fixed-height width need distinct qualifications.

* Sections 2–3 give an if-and-only-if test for the power law in terms of operator weight visible to the probe. It uses two exponential tilts, one of which detects depleted sites. Neither smoothness of a cumulant nor a convex rate function is required. For a pointwise statement the existence of ray limits is a separate test. An additional version uses finite-time spatial sums and tests a uniform leading edge without assuming ray limits.
* Sections 4–5 classify the possible ray-rate profiles on a sufficiently short open interval above the speed in the broad class in the question. They are precisely extended nonnegative **Baire class one** functions, subject to any imposed positivity requirement for an exterior cone. This means pointwise limits of continuous functions after compactifying the range. In particular every continuous positive exterior profile is possible, including every power with any coefficient, and there need be no power. We give the precise velocity and cone conventions below. A single deterministic local circuit with five qubits per cell can realize an arbitrary spacetime table inside its right light cone. The probe is fixed. There is no averaging over circuits. The gate schedule can depend on position and step. This freedom matters.
* Section 6 treats the question about time-independent Hamiltonians. Even the energy levels resolved by lattice momentum at every periodic size can coincide while the exponents at the same local probes are different. We include a derivation for two specific dispersions.

These are statements at the generality of the question. They do not predict typical exponents in a restricted random ensemble or classify possible profiles of translation-invariant autonomous Hamiltonians alone.

## 2. Two one-sided measurements of operator growth

Normalize $C$ by a fixed positive upper bound so $0\le C\le1$ for this section. This has no effect on divergent leading logarithms or ray rates. There is a direct operator-space formulation. For a translated finite probe, expand $W(t)$ in a local Hilbert–Schmidt basis of right singular vectors of the commutator map $D_V(X)=[X,V]$ and an orthonormal basis off the probe. Sum the squared coefficients on the nonzero singular subspaces. This is the weight $w$ outside the local commutant. Use normalized traces and divide the weight by a fixed squared norm bound so $w\le1$. The positive singular values are bounded above and away from zero for that fixed probe. Hence $C$ and $w$ agree up to fixed positive factors. The assertion follows in finite volume by singular value decomposition and passes to the tracial operator Hilbert space by the same finite family of projections. For a Pauli probe this simply counts the anticommuting strings with their squared amplitudes. If probes vary without a uniform lower bound on positive singular values, retain their exact squared singular-value weights, giving $C$ itself up to normalization. Zero weights are allowed.

Put $w_t(s)=w(\lfloor(v_*+s)t\rfloor,t)$ and let $l(s),u(s)$ be the lower and upper limits of $-t^{-1}\log w_t(s)$, using $-\log0=\infty$. Fix a short interval $0<s<b$ with
$$
 \inf_{d\le s<b} l(s)>0\qquad(0<d<b). \tag{2.1}
$$
For a positive ray power with existing rates this always holds after shrinking $b$. Define the tilt of the best signal and that of the weakest signal up to a given displacement by
$$
 H(q)=\max\{0,\sup_{0<s<b}(qs-l(s))\},\qquad
 L(q)=\max\{0,\sup_{0<s<b}(qs-U(s))\},\quad
 U(s)=\sup_{0<z\le s}u(z).
$$
In the pointwise test we keep the order of limits fixed. In particular, an exceptional ray must not be dropped as a set of zero measure. For a test using the whole spatial distribution at once see §3.

**Theorem 1.** Let $r>1$, $\alpha=r/(r-1)$, $a>0$ and $B=(r-1)a(ar)^{-\alpha}$. Then
$$
 l(s)\sim u(s)\sim a s^r
 \quad\Longleftrightarrow\quad
 H(q)\sim L(q)\sim Bq^\alpha\qquad(q\downarrow0). \tag{2.2}
$$
With the additional requirement $l(s)=u(s)$ for every sufficiently small positive $s$, this is exactly the ray law in the question, with $p=r-1=1/(\alpha-1)$. Equality of the two fixed-ray limits cannot be inferred from their leading asymptotics. Formula (2.2) separates a possible temporal failure from the spatial scaling test.

*Proof.* The supremum of $qs-a s^r$ over $s>0$ is $B q^\alpha$. If the left side holds, both $l(s)$ and $U(s)$ are between $(a\pm\epsilon)s^r$ near zero. By (2.1) the rest cannot contribute for sufficiently small $q$. This proves one direction.

Conversely $l(s)\ge qs-H(q)$. Using $q=ar s^{r-1}$ gives $l(s)\ge (a-o(1))s^r$. Choose any $y=y(q)$ within $o(q^\alpha)$ of the positive optimum for $L(q)$. Then
$$
 qy-U(y)=(B+o(1))q^\alpha,\qquad
 y\sim B\alpha q^{\alpha-1}.
$$
For the second assertion compare the same $y$ in $H((1\pm\epsilon)q)$ using $l(y)\le U(y)$. The upper and lower bounds on $y/q^{\alpha-1}$ are the forward and backward difference quotients of $Bz^\alpha$ at 1 in the limit, then let $\epsilon\downarrow0$. It follows that $U(y)\sim a y^r$. For any fixed $c>1$ choose $q=ar(cs)^{r-1}$. Now $y\sim cs$ and $u(s)\le U(y)$. Let $c$ decrease to 1 to finish. This use of the running worst signal is what makes the converse possible for nonmonotone profiles.

**Other exponents.** The preceding display uses the usual broadening range $p>0$. The pointwise test also handles a linear rate ($p=0$) or a prescribed power $r=1+p\le1$. First multiply each cost on the positive ray $s$ by $s^M$, choosing an integer $M$ with $r+M>1$. Equivalently use $w_t(s)^{s^M}$ there. Apply (2.2) at exponent $r+M$ to those modified costs, including the running supremum of the modified upper costs. Division by $s^M$ gives the equivalence on the original rays, with the same coefficient. The positivity condition away from zero is unchanged. No width conclusion follows in general from this test.

## 3. A version using finite-time sums

Here the test involves two positive spatial sums of the evolved operator and no prior ray rates. For $0\le s\le b$ use the same $w_t(s)$, and also $m_t(s)=\inf_{0\le z\le s}w_t(z)$. Define
$$
 H_t(q)=t^{-1}\log(1+\sum_s e^{qst}w_t(s)),\qquad
 L_t(q)=t^{-1}\log(1+\sum_s e^{qst}m_t(s)).
$$
Use one term per distinct site, at the left endpoint of its cell in $[0,b]$. Replacing the sums by maxima including 1 changes the functions by $O(\log(t+2)/t)$. Replacing grid suprema by continuous ones costs at most $q/t$.

Assume the uniform version of (2.1), i.e. positive lower exponential suppression uniformly away from zero on this interval. Then
$$
 \limsup_{t\to\infty}H_t(q)\sim
 \liminf_{t\to\infty}L_t(q)\sim Bq^\alpha
 \tag{3.1}
$$
is equivalent to the following statement. For $J_t=-t^{-1}\log w_t$, **every** sequence $t_i\to\infty$, $s_i\to s$ has all its limiting costs between $(a-\epsilon)s^r$ and $(a+\epsilon)s^r$ whenever $0\le s\le b_\epsilon$, for a sufficiently small $b_\epsilon>0$. Limits are taken in the extended reals. This includes zero cost at $s=0$ and allows subleading temporal fluctuations.

Indeed, under the sequential condition compactness gives the same power brackets up to an additive $o_t(1)$ uniformly on the smaller interval. A fixed violation along a subsequence would have a limiting displacement there. Taking the running maximum of $J_t$ preserves the bounds up to this error. The direct tilt proof applies. Conversely, for fixed small $q$ and all sufficiently large $t$ choose a maximizer of $qs+t^{-1}\log m_t(s)$, denoted $y_t$. The two limits in (3.1) and $L_t\le H_t$ give
$$
 q y_t+t^{-1}\log m_t(y_t)=(B+o(1))q^\alpha .
$$
Here and in the next estimates the error tends to zero as $q\downarrow0$ after taking $t$ sufficiently large for that $q$. One may allow errors $q^{\alpha+1}$ in the upper and lower limiting inequalities. The same difference-quotient squeeze using $H_t((1\pm\epsilon)q)$ gives $y_t\sim B\alpha q^{\alpha-1}$ in this order and $-t^{-1}\log m_t(y_t)\sim a y_t^r$. For any limiting displacement $s>0$ use $q=ar(cs)^{r-1}$ as before. Eventually $y_t$ lies strictly above the moving displacement, giving the upper bound. The lower bound follows from $H_t$ with $q=ar s^{r-1}$. At zero use the upper estimate at arbitrarily small positive displacement and nonnegativity. This proves the equivalence.

The test discriminates transport of appreciable weight from its local visibility. It can be used with bounds on the sums, without fitting a rate on each ray. The pointwise test in §2 is more general but does require ray information. Neither amounts to a shortcut for computing arbitrary interacting dynamics.

## 4. Independent values throughout a spacetime cone

**Theorem 2.** For any array $0\le D_{x,t}\le4$ with $t=1,2,\ldots$ and $1\le x<2t$, there is one predetermined circuit of bounded depth per step, with nearest-neighbor gates and fixed on-site Hermitian unitaries $W,V$ such that
$$
 C(x,t)=D_{x,t}\quad(1\le x<2t),\qquad C(x,t)=0\quad(x\ge2t).
$$
Here $C$ has its original normalization. The local dimension is 32, independent of the array. Gate angles are allowed to be real and inhomogeneous in space and time.

*Construction.* In cell $y$ use five qubits $S,F,D,\bar S,\bar F$. In each step $j=0,1,\ldots$, first apply commuting on-site gates
$$
 e^{i\theta^F_{y,j} Z_S Z_F},\qquad e^{i\theta^D_{y,j} Z_S Z_D}.
$$
Then shift $S$ one cell left, $F$ two cells left, their partners the corresponding distances right, and keep $D$ stationary. Opposite shifts of two wires by one use on-site swaps followed by swapping the partner in each cell with the active wire one cell to its left. These cross-cell swaps have disjoint qubits and may be split into even and odd bonds. Repeat for distance two. Consequently the shifts do not require a nonlocal translation gate.

Use $W=X_S$ at zero and $V=X_F X_D$ at the chosen cell. Pull all diagonal gates back to time zero by the permutations. They still commute. In the Heisenberg image of $W$ the bare $X$ is at $S_t$, the initial slow wire at position $t$. At step $j<t$ its position was $y=t-j$. It met $F$ from $x=y+2j=t+j$ and $D$ from $x=y=t-j$. Set the static gate at $j=0$ to the identity. Consequently each probe $1\le x<2t$ has exactly one possible interacting factor, including $x=t$ which uses the fast wire alone. All other gates can be removed from the norm of the commutator because they either commute with the bare $X$ or, after restricting to its path, commute with the probe. The exceptional factor yields
$$
 C(x,t)=4\sin^2(2\theta)
$$
by conjugation of an anticommuting Pauli. No initial ancilla state is specified or needed.

For $y\ge1$ program the fast gate using $(x,t)=(y+2j,y+j)$, and the static gate for $j\ge1$ using $(x,t)=(y,y+j)$. Take $\theta=\frac12\arcsin(\sqrt{D_{x,t}}/2)$. Set remaining gates to identity. These assignments are independent of the observation horizon. The same schedule realizes the **entire** table. For every fixed $t$ a sufficiently large finite interval contains the causal region, so the infinite-volume convention holds. In the exterior $t<x<2t$ even the total nonidentity operator weight in the probed cell is exactly $D_{x,t}/4$, since only the one fast qubit participates there through $Z_F$. Thus in that region the construction controls actual local weight.

## 5. Classification and counterexamples

Use a short open velocity interval $I=(v_*,v_*+b)$ containing no half-integer (endpoints may be half-integers). Any positive speed admits such a restriction with $b<v_*$. Measure units so that the construction has $1<v_*<v_*+b<2$, for example $v_*=4/3$, $b<1/6$. Other speeds can be obtained by a bounded number of microsteps per recorded step or by idling. More precisely observe the schedule after $m_t=\lfloor c t\rfloor$ microsteps with $v_*+b<2c$ and $c<v_*$. If $c<1$ use the first recorded time mapping to each $m_t$ to assign that row. The times sharing it differ by a bounded amount. In the realization below this only changes the arguments of continuous approximants by $O(1/t)$ and the exponent normalization by $1+O(1/t)$. Arbitrary discontinuous tables in Theorem 2 itself use $c=1$.

**Necessity.** Suppose the exterior limit exists on $I$, allowing infinity. Compactify costs by $J\mapsto e^{-J}$. The functions $f_t(v)=w(\lfloor vt\rfloor,t)^{1/t}$ on integer times are constant on floor cells. This subsequence also suffices for necessity in continuous time. At each boundary interpolate continuously only within distance $1/t^2$ of the boundary, leaving all other values unchanged for large $t$. Take the median of the three interpolations at times $t,t+1,t+2$. This function is continuous. For a fixed $v\in I$, at most one of the three samples can be in its interpolation zone eventually. Otherwise either $v$ or $2v$ would be within $2/t$ of an integer for arbitrarily large $t$. The other two samples converge to the compactified limit, hence so does the median. This proves the Baire-one requirement. It makes no uniform-convergence assumption.

**Sufficiency.** Let $e^{-J(v)}$ be a pointwise limit of continuous functions on $I$, with $J$ nonnegative, possibly infinite. Clip the approximants to $[0,1]$, then from below at $e^{-n}$ for the $n$th approximant and take negative logarithms. This gives continuous $0\le g_n\le n$ tending to $J$ in the extended sense. On compact subintervals exhausting $I$ choose a diagonal schedule $n(t)\to\infty$ slowly enough that a change of at most $K/t$ in the argument changes $g_{n(t)}$ by at most $1/n(t)$ there. For each successive compact take a slightly larger one inside $I$ and use uniform continuity before advancing the index. Here $K$ is fixed large enough to include rounding and any time rescaling above.

In Theorem 2 take $D_{x,t}=2\exp[-t g_{n(t)}(x/t)]$ on $I$. At any fixed $v\in I$ this gives exactly $J(v)$ as the ray rate. With idling or extra microsteps the $t$ on the right is the representative **recorded** time. At velocities below the speed use 2, and above the prescribed window use zero. If merely pointwise decay is required even at zero rates, add $t^{-1/2}$ to the assigned costs. If the definition requires uniform exponential smallness outside every strictly larger cone, the necessary condition is a positive lower bound on $J$ away from the speed on the prescribed interval. It is also sufficient. For $s=v-v_*$ let
$$
 m(s)=\min\{1,\inf_{s/2\le z<b}J(v_*+z)\}.
$$
Raise the approximate cost to at least $m(s)$. This cannot change the limit along $\lfloor vt\rfloor$, since for all nearby arguments the infimum is at most the target value. It enforces the required uniform bound. For $v_*>c$ the bare slow qubit is inside the front. These conclusions concern the stated probe and right direction. The construction does not assume spatial or temporal homogeneity.

Three consequences clarify the test.

* For every $a,p>0$ choose the exact cost $a s^{1+p}$ on the exterior, with zero cost inside. This realizes the ray law, and solving for a fixed height $0<C<2$ gives an offset $(\log(2/C)/a)^{1/(1+p)}t^{p/(1+p)}+O(1)$ in the unrescaled construction. The same gate placement permits any continuous positive nonpower profile.
* A single ordinary tilt can miss a failed power law. On the power table double the cost at each site $\lfloor(v_*+s_j)t\rfloor$ with $s_j=b\,2^{-j}$, $j\ge1$, counting repeated sites once. Fixed exceptional rays have twice the rate. All other fixed positive offsets eventually avoid the changes. The ordinary limiting tilt near zero is unchanged, by approximation of its maximizing ray by nonexceptional rays and the unmodified upper bound. Yet no single leading coefficient works. The second test detects the discrepancy. Alternating the modification at one isolated ray instead shows why existence must be checked separately.
* A ray asymptotic does not enforce a fixed-height width. For the same exterior power outside a shrinking velocity window one can install any divergent sublinear width $d(t)$ in position. In $0<x-v_*t\le M d(t)$ prescribe $2e^{-(x-v_*t)/d(t)}$. Farther out cap the original signal by $2e^{-M}$. This preserves every fixed positive ray rate, monotonicity in position and all fixed-height contour offsets $d(t)\log(2/C)+O(1)$ for $2e^{-M}<C<2$. The cap prevents an artificial second crossing.

## 6. Time-independent Hamiltonians, even at fixed momentum-resolved spectra

We use the prefix-parity construction and tail argument from [my earlier #3019, §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/9d7f90198299f2cb11d34465c9d5ff91c51488f8/pc-14454-spin-fronts/proof.md). We spell out the two bands so that the level comparison is explicit.

On an open interval take free number-conserving fermions with one-body symbol $-F(k)$ and map the occupation basis by $z_j=\sum_{i\le j} n_i\bmod 2$. A hop from $i$ to $j>i$ flips the prefix bits $z_i,\ldots,z_{j-1}$. Occupancy tests and the intervening fermionic sign are determined by $z_{i-1},\ldots,z_j$, with a fixed bit at the left boundary. This defines a finite-range spin Hamiltonian for a trigonometric polynomial, with translation-invariant bulk. Use the bulk interaction periodically on a ring when comparing momenta. Its infinite dynamics at fixed times is the same local limit as for open intervals, by the finite-range Lieb–Robinson bound.

The spin probe $Z_j$ is a fermionic prefix parity. Let $U$ be the one-body propagator, $P$ the projection onto sites $\le0$, $R$ the projection onto sites $>x$ and $K=RU^*PUR$. Then for the two spin $Z$ probes
$$
 C=2(1-\det(1-2K)^2),\qquad
 \tau=\operatorname{Tr}K=\sum_{j>x}(j-x)|a_j|^2,\quad
 a_j=\int_{-\pi}^{\pi}e^{ijk-itF(k)}\frac{dk}{2\pi}.
$$
Indeed total parity lets one replace the second prefix by its complementary suffix. The two reflections of the one-particle space use projections $Q=U^*PU$ and $R$. In a principal-angle plane with squared cosine $\lambda$, the square of their product has eigenvalues $e^{\pm4i\theta}$, $\lambda=\cos^2\theta$. The normalized Fock trace of a multiplicative one-particle unitary $T$ is $\det((1+T)/2)$ by diagonalizing and summing occupations. Each such plane therefore contributes $(1-2\lambda)^2$, with commuting directions contributing one. The cross-cut entries of $PUR$ have moduli $|a_j|$ at separation $j$. Finite-range exponential series tails at fixed time are square summable even with the separation multiplicity, giving convergence in Hilbert–Schmidt norm and hence trace norm for $K$. For $\tau\to0$ the determinant formula gives $C=8\tau+O(\tau^2)$.

For the right ray, when $v$ is below the maximum velocity and above the minimum, the commutator stays of order one. Here are details. Translate the cut $x$ to zero. In momentum space the transported projection $Q$ is the nonpositive spectral projection of $X/t+x/t-F'(k)$, $X=i\partial_k$. This follows by conjugating the position operator by $e^{itF(k)}$. The operators converge in strong resolvent sense to multiplication by $v-F'$ (convergence on trigonometric polynomials suffices, or apply the resolvent identity there to the dense range of $v-F'-i$ on that core). Zero is not an atom of the limit. Hence the projections converge strongly to multiplication by $1_{F'\ge v}$. This nonconstant real function has a nonzero Fourier coefficient at some positive distance. In particular the cross-cut Hilbert–Schmidt weight of $(1-R)QR$ has positive liminf by testing just one matrix entry. This weight squared is $\operatorname{Tr}(K-K^2)$. The determinant squared is bounded above by $\exp[-4\operatorname{Tr}(K-K^2)]$, proving the assertion.

The exponential moment of $|a_j|^2$ at tilt $q>0$ is given by Parseval on $k+iq/2$. Its limiting log divided by time is
$$
 \Lambda(q)=2\max_k\operatorname{Im}F(k+iq/2).
$$
Take
$$
 F_1=\sin k,\qquad F_2=\tfrac43\sin k-\tfrac16\sin(2k).
$$
Both have maximum velocity 1, since $F_2'=1-\tfrac23(1-\cos k)^2$. With $u=q/2$ the maxima are
$$
 \Lambda_1=2\sinh u=q+q^3/24+O(q^5),\qquad
 \Lambda_2=2\left(\tfrac23\tanh u+\tfrac16\sinh(2u)\right)
 =q+q^5/120+O(q^7).
$$
For the second maximize a concave quadratic in $\cos k$ at $1/\cosh u$.

For $v>1$ close to one, $\tau$ has rate $\sup_{q>0}(qv-\Lambda(q))$. The upper bound on $\tau$ follows from $z\le e^{qz}/(eq)$ for positive $z$. For the lower bound tilt the probabilities by $e^{qj}$ with $\Lambda'(q)=w>v$ close to $v$. Under this tilt $j/t$ is within $\epsilon<w-v$ of $w$ with probability tending to one, by applying the two exponential bounds using $\Lambda(q\pm h)-\Lambda(q)$ at small $h$. On this event $j-x\ge1$ eventually. Undo the tilt and let $\epsilon\downarrow0$ and $w\downarrow v$. Convexity and strict local convexity ensure the optimizer is the indicated small $q$. The rate is positive, hence also the rate of $C$. Legendre optimization gives $p=1/2$ and $1/4$ respectively.

Put the two spin chains in two layers of each cell. For the first Hamiltonian assign bands $(F_1,F_2)$ to the layers and for the second assign $(F_2,F_1)$. Use $Z$ on the **first** layer at both fixed probes in both experiments. An on-site swap throughout the ring intertwines the Hamiltonians and commutes with lattice translation. Thus the spectra are identical, with multiplicities, at each lattice momentum, at every periodic size larger than the interaction range. The exponents nevertheless differ. This comparison deliberately uses a spectator layer and retains the same measured operator. The earlier single-chain construction in #3019 also gives an open-boundary comparison without that spectator. Neither comparison tests a statistical correlation imposed by additional hypotheses about chaos.

## Conclusion

At the stated generality the feature fixing a power is the growth of visible operator weight together with the absence of sufficiently deep local deficits, quantified by the two transforms. A common tilt power $\alpha$ gives $p=1/(\alpha-1)$. Locality and a speed alone leave the exterior profile as free as the pointwise-limit requirement permits. Width laws require separate control of moving displacements.
