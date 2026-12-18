# Equal butterfly speeds, independently tunable front powers and identical spectra

Denis Titov · Independent researcher · [PC-14454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14454)

## 1. Results

Consider the normalized infinite-temperature **squared commutator** $C(x,t)$ in the question. First take the thermodynamic limit, then let $t\to\infty$. We give a negative result on universality and a positive characterization in a class of time-independent spin chains.

1. For any integers $m,r\ge1$ a translation-invariant finite-range **qubit** chain with one Pauli $Z$ at the origin and a single $Z$ probe has speed one in both directions, with
$$
p_{\rm right}=1/(2m),\qquad p_{\rm left}=1/(2r).
$$
The powers describe both actual ray rates and fixed low contours. The Hamiltonian and its entrywise conjugate in the spin basis have identical spectra at every finite open length, with these powers interchanged at the same probes. There is no function of energy levels alone that gives $p$ in this generality.
2. In the full scalar-band family below, with several maximizers allowed, the least flat of the global velocity maxima determines the pointwise exterior rate near the front. We compute its coefficient. With a unique maximum, the logarithmic law extends to the whole moderate-deviation region and a Fredholm determinant gives the limiting profile. The signal stays of order one on the inside. No averaging over position, time or Hamiltonians is required.
3. A local time-independent chain can have a sharp ballistic speed with **no ray-rate limit** on any sufficiently close exterior ray. We also give an example where a ray law exists but does not predict all fixed-height contour separations. These two examples use spatial inhomogeneity.
4. Section 10 states a transferable criterion using exponential moments and a condition comparing point values with tails.
5. Section 11 constructs a fixed local circuit with an existing ray rate that violates the pure-power form by a logarithm. A variation realizes every exterior power $p>1$.

The model is integrable. A classification of general interacting homogeneous systems and possible statistical correlations within chaotic ensembles remain open. We do not infer typicality from tuned examples.

## 2. A single-qubit realization and the exact observable

Take a real nonconstant trigonometric polynomial $F(k)$ of period $2\pi$. On a finite interval of sites with open ends, use the restriction of the one-particle hopping matrix with Fourier symbol $-F(k)$. Use the convention $\hat\psi(k)=\sum_j\psi_j e^{-ijk}$. Take the number-preserving fermionic second quantization as Hamiltonian. Conjugate by the following real change of basis from ordered occupation bits to spin bits:
$$
z_j=\sum_{\ell\le j} n_\ell\pmod2,\qquad Z_j=(-1)^{z_j}.
$$
It is bijective with the predecessor at the left boundary set to zero. The resulting Hamiltonian is local. A hop between $i<j$ needs the bits determining $n_i,n_j$ and the fermionic sign $(-1)^{\sum_{i<\ell<j}n_\ell}$. All of these use only $z_{i-1},\ldots,z_j$. The hop flips $z_i,\ldots,z_{j-1}$ and no other bits. On-site energies use two adjacent bits. Thus range and strength are bounded at fixed $F$, and the bulk rule is translation invariant. The construction specifies an ordinary spin Hamiltonian without a parity superselection restriction on the measured qubits.

Write $U$ for the one-particle propagator, with infinite-volume multiplier $e^{itF(k)}$. Let $P$ project onto sites $\le0$, $R$ onto sites $>x$, where $x\ge0$. In the occupation picture $Z_0(t)$ is the multiplicative second quantization of $1-2Q$, $Q=U^*PU$. The right probe $Z_x$ similarly uses $1-2R$ up to total parity, which commutes and cancels in the fourfold product. Put $B=PUR$, $K=B^*B=RQR$ on the right subspace. Then
$$
C(x,t)=2\left(1-\det(1-2K)^2\right). \tag{1}
$$
For a proof, the normalized Fock trace of a unitary's multiplicative lift is the determinant of $(1+V)/2$ for the lifted one-particle unitary $V$, by diagonalization. Here $V=[(1-2Q)(1-2R)]^2$. For each eigenvalue $\lambda\in(0,1)$ of $RQR$, a normalized eigenvector and its normalized component under $(1-R)Q$ span a plane of two reflections, with squared cosine $\lambda$. The product has eigenvalues $e^{\pm 2i\theta}$, $\cos^2\theta=\lambda$. The trace determinant contributes $\cos^2(2\theta)=(1-2\lambda)^2$. Orthogonal planes are obtained from orthogonal eigenvectors. Commuting remainders contribute one, including $\lambda=1$. Expanding the commutator of the Hermitian unitaries gives (1).

Using $a_s(t)=\int_{-\pi}^\pi e^{isk-itF(k)}\,dk/(2\pi)$, the limiting matrix of $B$ from right to left has entries $\overline{a_{x+1+i+j}(t)}$, $i,j\ge0$. In particular
$$
\tau(x,t)=\operatorname{Tr}K=\sum_{s>x}(s-x)|a_s(t)|^2. \tag{2}
$$
At fixed $t$, finite open propagators converge entrywise by their exponential series. For finite range $d_0$, entries at distance $s$ have magnitude bounded by the tail starting at $\lceil s/d_0\rceil$ in the exponential series with argument $|t|\|F\|_\infty$. This dominates the cross-cut sum of squares with its linear multiplicity. Thus $B$ converges in Hilbert–Schmidt norm and $K$ in trace norm, justifying the Fredholm determinant and the specified order of limits.

Since $0\le K\le1$,
$$
0\le C\le \min(2,8\tau),\qquad
\det(1-2K)^2\le\exp[-4\operatorname{Tr}(K(1-K))],\qquad
C=8\tau+O(\tau^2)\quad(\tau\downarrow0). \tag{3}
$$
Indeed the factors are $1-4\lambda(1-\lambda)$ and $\sum\lambda^2\le\tau^2$. In the trace in (3) the product $K(1-K)$ is taken inside the trace.

## 3. Inside the cone

Let $g=F'$, $v_*=\max g>0$. For $x/t\to v$ with $0\le v<v_*$, $C(x,t)\to2$.

Translate the cut at $x$ to zero. In these coordinates $Q$ is the projection onto the nonpositive spectrum of
$$
X/t+x/t-g(k),\qquad X=i\partial_k ,
$$
by conjugating position with $e^{itF}$. This projection converges strongly to multiplication by $\mathbf1_{\{g>v\}}$. Indeed the operators converge on trigonometric polynomials to the bounded multiplication operator $v-g$. Resolvents at $\pm i$ converge there on the dense set obtained by applying $v-g\pm i$ to those polynomials, by the uniform resolvent bound. Continuous spectral cutoffs followed by approximation of the step then give the projection limit, since the level set $g=v$ has zero measure.

In these coordinates $\operatorname{Tr}(K(1-K))=\|(1-R)QR\|_2^2$ with Hilbert–Schmidt norm. The limiting cross-cut sum of squares is infinite. The nontrivial finite union of arcs $\{g>v\}$ has Fourier coefficients at distance $s>0$ of the form $\sum_j\pm e^{isk_j}/(2\pi i s)$ with distinct jump points. Weighting their squares by $s$ gives a divergent harmonic sum from the diagonal terms and bounded oscillatory partial sums from the others. Taking finite subsums before the limit shows divergence of the trace. Equation (3) proves the assertion.

## 4. Exterior logarithm from a positive sum

Use the displacement distribution $p_t(s)=|a_s(t)|^2$. It has mass one. The shifted Fourier series gives the exact identity
$$
Z_t(q)=\sum_s e^{qs}p_t(s)=\int e^{2t\,\Im F(k+iq/2)}\,\frac{dk}{2\pi},\qquad
\Lambda(q)=\lim_{t\to\infty}t^{-1}\log Z_t(q)=2\max_k\Im F(k+iq/2). \tag{4}
$$
The integral is over one period. The limit follows by upper bounding the integrand and lower bounding it on any open neighborhood of a maximizer. This uses the exponential tilt of [Cedzich et al.](https://arxiv.org/abs/2408.02108). The positive tail in (2) permits a matching lower bound without assuming any single oscillatory amplitude is separated from zero.

We will prove that $\Lambda$ is analytic and strictly convex for sufficiently small $q>0$, with right slope $v_*$ at zero. For $v>v_*$ sufficiently close, let $q_v$ solve $\Lambda'(q_v)=v$. Then for **any** integer sequence $x/t\to v$,
$$
-\lim_{t\to\infty}t^{-1}\log C(x,t)=I(v)=q_v v-\Lambda(q_v). \tag{5}
$$
Indeed $\tau\le (e q)^{-1}e^{-q x} Z_t(q)$ for any positive $q$, giving the upper bound on the response. This also yields exponential decay at every fixed $v>v_*$ by taking $q$ small. For the other bound take $w>v$ close, tilt the distribution by $e^{q_w s}/Z_t(q_w)$ and restrict to $|s/t-w|<\epsilon<w-v$. This event has tilted probability tending to one. For example the logarithmic upper bound on the right error divided by $t$ is $\Lambda(q_w+h)-\Lambda(q_w)-h(w+\epsilon)<0$ for small $h>0$, with the left error handled by $-h$. On the event the weight $s-x$ in (2) is eventually at least one. Undo the tilt at cost at most $e^{q_w(w+\epsilon)t}/Z_t(q_w)$. Send $\epsilon$ to zero and $w$ down to $v$, and use (3).

## 5. Determining the power and its coefficient

At each global maximum $k_j$ of the real velocity write
$$
g(k_j+u)=v_*-c_j u^{2m_j}+O(u^{2m_j+1}),\qquad c_j>0.
$$
There are finitely many such points and finite orders by analyticity. Put $m=\min_j m_j$, $c=\max\{c_j:m_j=m\}$, $d=2m+1$, $\theta=\pi/(2m)$. We claim
$$
\begin{split}
\Lambda(q)&=v_*q+bq^d+O(q^{d+1}),\qquad
 b=\frac{c}{2^{2m}d\,\sin^{2m}\theta},\\
I(v_*+\delta)&\sim\frac{4m}{2m+1}\sin\theta\ c^{-1/(2m)}
 \delta^{1+1/(2m)}. \tag{6}
\end{split}
$$
Thus among tied velocity maxima the least flat controls this exterior rate.

Here are details ensuring the expansion can be differentiated. Put $y=q/2$. Outside fixed neighborhoods of the maxima, $\Im F(k+iy)/y$ converges uniformly to a function strictly below $v_*$. Near a maximum write $a=m_j$. Taylor expansion, using reality on the real axis, gives
$$
\Im F(k_j+u+iy)=v_*y-\frac{c_j}{2a+1}\Im(u+iy)^{2a+1}
  +O(y(|u|+y)^{2a+1}).
$$
When $|u|\ge M y$ with $M$ sufficiently large and $u$ sufficiently small, the correction is bounded above by $-\gamma y|u|^{2a}$ for some $\gamma>0$. On $u=y z$ with bounded real $z$ the rescaled correction is analytic in $(z,y)$ and at $y=0$ is proportional to
$-\Im(z+i)^{2a+1}/(2a+1)$. Its critical points occur at $z=\cot\phi$ with $\phi=j'\pi/(2a)$, $1\le j'<2a$, with values $(-1)^{j'+1}/[(2a+1)\sin^{2a}\phi]$. The maximum is positive, attained at the two extreme angles (one point if $a=1$). Both maxima have strictly negative second derivative. Consequently all possible maximizers for small $y>0$ are among finitely many analytic branches by the implicit function theorem. Their values are analytic at zero. A pair of branches is either identical in value or has a definite ordering on some right neighborhood. The largest therefore gives a single analytic expansion there. Comparing its first nonzero correction gives exactly $b$ in (6). In particular $\Lambda''(q)>0$ for small positive $q$. Substituting $q_{v_*+\delta}\sim(\delta/(db))^{1/(d-1)}$ in (5) proves the second line of (6).

## 6. Between fixed rays and the edge

Assume a **unique** velocity maximum $k_0$ in this direction. Let $\delta=x/t-v_*>0$ tend to zero with $t\delta^{d/(d-1)}\to\infty$. Then
$$
-\log C(x,t)\sim t\,(d-1)b\left(\frac{\delta}{db}\right)^{d/(d-1)} . \tag{7}
$$
Taking the fixed-ray limit first would not justify this statement for slowly growing deviations.

To prove it set $q=(\delta/(db))^{1/(d-1)}$, $T=tq^d$. For $q\downarrow0$, $T\ge1$ the proof of Section 5 gives
$$
C_1 q T^{-1/2}e^{t\Lambda(q)}
 \ \le\ Z_t(q)\ \le\ C_2 q e^{t\Lambda(q)}. \tag{8}
$$
For the lower bound integrate within a constant times $q/\sqrt T$ of an actual maximum. In rescaled coordinates the second derivatives of the exponent are bounded by a constant times $T$. The interval $|k-k_0|\le Mq$ gives the stated upper bound there. Outside it the relative integrand is bounded by $\exp[-\gamma' t q |k-k_0|^{d-1}]$ using circular distance and decreasing $\gamma'>0$ if needed. Its integral is $O(q)$ by $T\ge1$.

The upper estimate for $\tau$ in Section 4 now cancels the factor $q$. For the lower estimate use the tilt at $r q$, where $r>1$ is fixed close to one. Under it,
$$
\frac{s-v_* t}{t q^{d-1}}\ \longrightarrow\ db r^{d-1}
$$
in probability. Indeed the normalized log moment of this variable at argument $hT$, divided by $T$, tends to $b[(r+h)^d-r^d]$ for $|h|<r$, by the ratio of (8) at the two tilts. The factors $q$ cancel even if $|\log q|$ is much larger than $T$. Exponential Markov bounds at small positive and negative $h$ give the limit. Choose a window of radius $\epsilon$ around $db r^{d-1}$ staying above $db$. On it $s-x$ exceeds a positive constant times $t q^{d-1}$. After undoing the tilt its product with the lower prefactor in (8) is at least a positive constant times $\sqrt T$. Thus
$$
\liminf T^{-1}\log\tau\ge b r^d-r(db r^{d-1}+\epsilon).
$$
Sending $\epsilon\downarrow0$ and $r\downarrow1$ matches the upper bound $-(d-1)b$. Now use (3).

## 7. Fixed-height contours

Still assume a unique maximum. Set $L=(ct)^{1/d}$ and let $(x-v_*t)/L\to z$ finite. Define the real higher-order Airy function and a Hankel operator on $L^2(0,\infty)$ by
$$
A_d(u)=\int_{\mathbb R+i}\exp(i(u w+w^d/d))\,\frac{dw}{2\pi},\quad
H_z(a,b')=A_d(z+a+b').
$$
The line at height one gives absolute convergence, and reality follows by reflection in the imaginary axis. Then
$$
C(x,t)\to C_\infty(z)=2\left(1-\det(1-2H_z^* H_z)^2\right). \tag{9}
$$

For details, shift the integral for $a_s$ by $i/L$, with no endpoint contribution by periodicity. On setting $k=k_0+w/L$, remove the phase $e^{isk_0-itF(k_0)}$. The rescaled exponent for $(s-v_*t)/L\to u$ converges to $i(uw+w^d/d)$. The estimates of Section 5 bound its exponential in modulus by
$$
C_3 e^{-(s-v_* t)/L}\exp(-C_4|\Re w|^{d-1}),\qquad C_4>0,
$$
using a period centered at $k_0$. This gives local uniform convergence of the rephased $L a_s$ to $A_d(u)$ and the corresponding exponential bound. The phases in the matrix of Section 2 factor into row and column phases. Identify basis vectors with normalized indicators of consecutive cells of width $1/L$. The resulting integral kernel has entries $L$ times the corresponding rephased matrix entries, converges pointwise almost everywhere to $H_z$, and is dominated by a constant times $e^{-a-b'}$ for bounded offsets. This proves Hilbert–Schmidt convergence. Products converge in trace norm by the Hilbert–Schmidt product bound, giving (9) by continuity of the Fredholm determinant.

For large $z$, $H_z^*H_z$ has norm below $1/2$ and its trace tends to zero. The kernel of this positive operator is
$\int_z^\infty A_d(a+w)A_d(b'+w)\,dw$.
Consequently it decreases in operator order with $z$, strictly in trace since the entire function $A_d$ cannot vanish on an interval (Fourier uniqueness on the shifted line). Eigenvalue monotonicity and the convergent product show that $C_\infty$ is positive, continuous and strictly decreasing there. The same contour bound gives $C(x,t)\le C_5 \exp[-2(x-v_*t)/L]$ for $x\ge v_*t$ at large times. For every sufficiently small fixed $\eta>0$ the outermost integer site with $C\ge\eta$ is therefore
$$
v_*t+L z_\eta+o(L),\qquad C_\infty(z_\eta)=\eta
$$
on this decreasing part. This follows by testing one offset just below the crossing and using (9) along subsequences of any bounded larger offsets, with the exponential bound excluding unbounded larger ones. Two distinct such levels have separation asymptotic to a positive constant times $t^{1/d}$.

## 8. Equal speeds designed independently of both powers

For $m\le r$ choose a polynomial $w(s)>0$ on $(-1,1)$ with exact zero orders $m-1,r-1$ at $1,-1$ and $\int_{-1}^1 w(s)\arcsin s\,ds=0$. For $m=r$ use $(1-s^2)^{m-1}$. Otherwise use a positive combination of
$$
(1-s)^{m-1}(1+s)^{r-1},\qquad (1-s)^r(1+s)^{r-1}.
$$
The integrals against $\arcsin$ have opposite strict signs by comparing $s$ with $-s$ for $s>0$. Define
$$
P(s)=-1+2\frac{\int_{-1}^s w(h)\,dh}{\int_{-1}^1 w(h)\,dh},
\qquad g(k)=P(\cos k),\qquad F(k)=\int_0^k g(h)\,dh.
$$
A uniform angle has $\Pr(\cos k\ge s)=1/2-\arcsin(s)/\pi$. Thus $g$ has zero average and $F$ is an odd real trigonometric polynomial. Its derivative has extrema $1,-1$ at $0,\pi$, with deficits of orders $2m,2r$ respectively. Interchange by negation for $m>r$.

For example, $m=1,r=2$ uses $w=3(1+s)+8(1-s)^2(1+s)$. The two integrals against $\arcsin$ before weighting are $\pi/4$ and $-3\pi/32$. This is a hopping model of range four before the local spin encoding.

Reflection takes the prefix parity into a suffix parity, differing from a prefix at the adjacent cut by conserved total parity. Both cuts shift together, preserving separation. It changes $F(k)$ to $F(-k)=-F(k)$. Equivalently, the hopping matrix is purely imaginary in this example and throughout the odd family. Entrywise complex conjugation changes the many-body Hamiltonian into its negative, with the same unordered levels including multiplicities on every open interval. The real basis permutation of Section 2 preserves this fact. Measuring the right-going front for these two Hamiltonians with identical spin probes gives the two exponents stated in Section 1. This comparison makes no claim of matching eigenvalues at each fixed signed momentum.

## 9. What a ballistic speed by itself does not ensure

**A pointwise ray limit can fail.** Put two independent chains in the same cells. A uses one spin per cell and right order $m=2$ from Section 8. B uses the $m=1$ chain. In each positive cell put either one or two consecutive B spins. Add an idle spin when needed to keep the dimension constant. Use one B spin in cell zero and read the first B spin in each cell. The B displacement $b(x)$ to cell $x$ is the sum of the cell lengths from zero to $x-1$. Take successive positive blocks ending at $2^{2^j}$, alternating lengths one and two per cell. On the negative half use single lengths. This relabeling leaves finite range and uniform strength intact.

At both endpoints use the product of the two local Z probes. Since the fourfold traces multiply, (1) gives
$$
\max(C_A,C_B)\le C=C_A+C_B-C_A C_B/2\le C_A+C_B,\quad C_B=C_B(b(x),t).
$$
Inside speed one the A response tends to two. Outside it both vanish exponentially since $b(x)\ge x$ and (2) decreases with displacement. At $x=\lfloor vt\rfloor$ with $v>1$ close to one, choose times putting $x$ at successive block ends. Along one subsequence $b(x)/x\to1$. The logarithmic rate is then the smaller of the rates from (6), that for $m=1$ since $\delta^{3/2}=o(\delta^{5/4})$. Along the other subsequence $b(x)/x\to2$, so B is exponentially smaller than A by a fixed positive rate bound from (4) at velocity at least $3/2$. The rate on this subsequence is the $m=2$ one. Hence there is no limit at any such ray.

**Even a ray law can miss contour scales.** Use two $m=1$ chains and choose the extra B spins so $b(x)=x+\lfloor (x-1)^\beta\rfloor$ for $x\ge1$, with $1/3<\beta<1$ and $b(0)=0$. Add a static finite-dimensional local selector at the origin. Use there $W=P_0 Z_A+(1-P_0)Z_B$ with $P_0$ a selector projection of normalized rank $a$, and at the remote cell $V=Z_A Z_B$. Then $C=a C_A+(1-a) C_B$, exactly. The ray rate near one is the same as for either chain, by (5) since $b(x)/x\to1$.

Choose rational $a>0$ small. Fix an offset $z$ with $C_\infty(z)>0$. Take levels $0<\eta_1<a C_\infty(z)$ and $2a<\eta_2<(1-a) C_\infty(z)$. Both levels may be chosen small. At the first level the outermost crossing is $t+O(t^{1/3})$ by the A signal at offset $z$ and the uniform exterior bound of Section 7 for both chains. At the second level it is within $O(t^{1/3})$ cells of the last cell with $b(x)\le t$. Indeed the B displacement can hit $t+zL$ up to two sites and beyond that scale its tail vanishes while A contributes at most $2a$. The second crossing is $t-t^\beta(1+o(1))$, giving a separation of order $t^\beta$. This example explains the uniformity qualification on fixed-height contours in the question.

## 10. A criterion without the free-particle representation

Here is a sufficient test applicable also to other local dynamics. Let
$$
M_t(q)=\sum_{x\ge0}e^{q x} C(x,t),\qquad
S_t(v)=\sum_{x\ge\lfloor vt\rfloor} C(x,t).
$$
Assume $\Lambda_C(q)=\lim t^{-1}\log M_t(q)$ is finite, differentiable and strictly convex on a right neighborhood of zero, extends continuously with value zero, and has right derivative $v_B$. For $v$ just above $v_B$ the proof of (5), tilting $C$ itself and taking the tail without the linear weight, gives
$$
-\lim t^{-1}\log S_t(v)=q_v v-\Lambda_C(q_v),\qquad \Lambda_C'(q_v)=v .
$$
The point value has this rate **iff** $\log[S_t(v)/C(\lfloor vt\rfloor,t)]=o(t)$, interpreting a zero denominator as an infinite discrepancy. For example it suffices to control the maximum above the cut by a subexponential multiple of the cut value up to a large fixed multiple of $t$, with farther tails negligible by an exponential moment. This separates a moment computation from the possibility of missing weight at individual sites.

With that condition, $\Lambda_C(q)=v_B q+b q^{1+1/p}(1+o(1))$ for $b,p>0$ gives precisely the desired power with coefficient $p^p/[(p+1)^{p+1} b^p]$. The converse holds under the same conditions by convex duality near the exposed boundary. In both directions bracket the nonlinear part between the two pure powers with coefficients differing by an arbitrarily small amount and optimize the affine difference. The optimizing slope tends to the boundary, so the local bracket suffices.

## 11. A ballistic circuit with a genuine ray limit and no pure power

Failure of the limit in Section 9 is not the only obstruction. Here is a deterministic, spatially inhomogeneous, finite-depth-per-period circuit, with fixed finite on-site dimension and a time-independent gate schedule repeated every period. It has a ray rate on $2/3<v<1$, yet as $v\downarrow2/3$ its asymptotic behavior is
$$
I(v)\sim \frac{(v-2/3)^2}{4b(2/3)^3\log(1/(v-2/3))},\qquad b=\frac{1}{8\zeta(2)}. \tag{11}
$$
Thus there is no $a>0$ and no fixed $p$ in the proposed pure-power equivalence. Fixed low contours have separation of order $\sqrt{t\log t}$. No random gate average is used.

### 11.1. A local implementation

Use qubit registers $A,B,D$ in each cell, one partner for each of these three, a marker $M$ and a control bit. State the gates in the order of **conjugation of observables**. The physical unitary can always be taken as the adjoint of this conjugating circuit. During one period:

1. Apply controlled flips from $A$ and from $B$ onto $M$ in the same cell.
2. At entrances of a fixed partition into blocks, swap $A,B$ controlled by the static local bit.
3. Apply the wire permutation $A_i\to A_{i+1}$, $B_i\to D_i$, $D_i\to B_{i+1}$, called $\sigma$, and its inverse on the partners. First swap each primary with its partner, then swap the partner at $j$ with primary $\sigma(j)$. Each stage is disjoint on registers. All gates have range at most one, with a bounded number of layers even if disjoint cells are required.

Take $W=X_{A_0}$ and $V_x=Z_{M_x}$, with a block beginning at zero. Conjugation is block diagonal in the static bits. In each fixed sector, $W$ is a single moving Pauli X with a trail of X markers. The first step marks the current cell once because a control-X operator of a controlled flip acquires a target X, while a target X stays fixed. The D slot inserts one delay and never marks. A given cell is visited in A or B just once. The entrance swap chooses the fast lane A or the slow lane B for the entire block. Conditional on the earlier bits the two choices are equiprobable under the normalized trace, since each entrance sees a fresh uniform bit. This gives independent lane choices. Unused qubits cancel in the normalized trace. All calculations at fixed time involve finitely many cells, so the thermodynamic limit poses no problem.

For $x>0$ split the first $x$ cells $[0,x)$ into their block lengths $\ell_j$, cutting the final block if necessary. The first arrival time at cell $x$ is
$$
T_x=\sum_j\ell_j(1+\xi_j),\qquad
C(x,t)=4\Pr(T_x\le t-1), \tag{12}
$$
where the $\xi_j$ are independent fair bits. The one-tick shift accounts for marking at the start of a period. The amplitude four is the squared commutator of anticommuting Pauli operators. Time is integer in periods and the response decreases with $x$.

### 11.2. Deterministic lengths and the rate

Concatenate stages $k=1,2,\ldots$. Stage $k$ contains $\lfloor k^3/\ell^3\rfloor$ blocks of length $\ell$ for $1\le\ell\le k$, in increasing length order. On negative sites one may use singleton blocks. Stage length is $\zeta(2)k^3+O(k^2)$ by summing the rounding errors weighted by $\ell$. After $K$ stages the length is asymptotic to $\zeta(2)K^4/4$, so a partial stage costs a vanishing fraction of the length.

Write $Y_x=3x/2-T_x$. For fixed $q\ge0$,
$$
\lim_{x\to\infty}x^{-1}\log\mathbb E e^{qY_x}
 = A(q)=\frac1{\zeta(2)}\sum_{\ell\ge1}\ell^{-3}\log\cosh(q\ell/2). \tag{13}
$$
Indeed, counts per unit length converge at each fixed $\ell$ and the series tail beyond $L$ is controlled by a constant times $q\sum_{\ell>L}\ell^{-2}$, using the stage counts. A final partial stage has contribution at most $q/2$ times its length. The derivative is continuous and strictly increasing from zero to $1/2$ by termwise differentiation and domination by $\ell^{-2}/2$ before normalization. The same exponential tilt as in Section 4 now gives
$$
I(v)=v\sup_{q\ge0}\{q(3/2-1/v)-A(q)\},\qquad 2/3<v<1.
$$
For the lower probability bound tilt to a slope slightly above $3/2-1/v$, then send it down. For $0<v<2/3$ the law of large numbers gives $C\to4$, since $\operatorname{Var}(T_x)\le x\,\max_j\ell_j/4=o(x^2)$. Thus the speed is $2/3$.

At small $q$, split (13) at $\lfloor1/q\rfloor$. Below the split, use $\log\cosh z=z^2/2+O(z^4)$ and $\tanh z=z+O(z^3)$. Above it use $\log\cosh z\le z$ and $\tanh z\le1$ for nonnegative $z$. This gives
$$
A(q)=b q^2\log(1/q)+O(q^2),\qquad A'(q)=2b q\log(1/q)+O(q).
$$
Hence the dual value at small positive slope $h$ is asymptotic to $h^2/(4b\log(1/h))$, by $q\sim h/(2b\log(1/h))$. Since $h=3/2-1/v\sim(v-2/3)/(2/3)^2$, this proves (11).

For the width, the sum of block lengths squared in stage $k$ is $k^3\log k+O(k^3)$. The last partial stage is negligible on summing. Hence $\operatorname{Var}(T_x)\sim x\log x/(16\zeta(2))$. The largest summand scale is $O(x^{1/4})$, negligible compared with the standard deviation. The normalized sum is asymptotically Gaussian, for instance by expanding the product of its characteristic cosines at fixed argument using this maximal bound. At $x=\lfloor v_B t+z\sqrt{t\log t}\rfloor$, $v_B=2/3$, (12) tends to $4\Phi(-6\sqrt{\zeta(2)/v_B}\,z)$ for the standard normal distribution function $\Phi$. Monotonicity yields the stated contour separation.

### 11.3. A continuum of exterior powers

With the same gates, instead use $\lfloor(k/\ell)^\alpha\rfloor$ blocks for $1\le\ell\le k$, $2<\alpha<3$. The analogous stage length is $\zeta(\alpha-1)k^\alpha+O(k^2)$ and (13) uses $\ell^{-\alpha}/\zeta(\alpha-1)$. Then
$$
A(q)\sim q^{\alpha-1}
\frac{\int_0^\infty u^{-\alpha}\log\cosh(u/2)\,du}{\zeta(\alpha-1)}.
$$
This is a Riemann sum with tails bounded by the integrable powers $u^{2-\alpha}$ at zero and $u^{1-\alpha}$ at infinity. The same tilt and local power duality give $p=1/(\alpha-2)$, hence every $p>1$ for exterior rays. Singleton blocks give $p=1$. The order of limits matters. A contour statement for the continuum of exponents does not follow just from the fixed-ray calculation.

[Source comparison and checks](review.md) · [Reproduction](README.md)
