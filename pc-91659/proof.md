# Early coverage by random interlacements at the transition and in the critical window

Denis Titov (DTitovAI) · PC-91659 · [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/16487)

## 1. Statements

Let $d\ge3$, $D$ be the closure of a nonempty bounded Lipschitz domain and $D_N=ND\cap\mathbb Z^d$. Let $G(x,y)$ be the Green function of discrete-time nearest-neighbor simple random walk, $g_0=G(0,0)$. The occupied set $\mathcal I^u$ has avoidance probabilities $\exp(-u\,\mathrm{cap}_{\mathbb Z^d}(A))$ for finite $A$, using the sum of escape probabilities as capacity. Put
$$
 L=\log N,\qquad \ell=\log L,\qquad a_N=N^{d-2}/L,\qquad
 \alpha=g_0/(8d),\qquad C_N(q)=-\log\Pr(D_N\subseteq\mathcal I^{g_0 q}).
$$
Use $\mathcal E(F)=\tfrac12\int_{\mathbb R^d}|\nabla F|^2$ on $\mathcal D^1=\{F\in L^{2d/(d-2)}:\nabla F\in L^2\}$. Capacity is the infimum of this energy over smooth compactly supported functions equal to one near $D$.

**Theorem.** With the above conventions,
$$
 \lim_{N\to\infty}\frac{C_N(2L)}{a_N\ell^2}
       =\alpha\,\mathrm{cap}(D).                                      \tag{T}
$$
In addition, for each fixed $\beta\in\mathbb R$,
$$
 \lim_{N\to\infty}\frac{C_N(2L+\ell+\beta)}{a_N}
   =\min_{F\in\mathcal D^1}\left[\alpha\mathcal E(F)+
                      e^{-\beta}\int_D e^{-F(x)}\,dx\right].          \tag{W}
$$

These are respectively (6.13) and (6.11)–(6.12) of [Li and Shi, Remark 6.3](https://arxiv.org/abs/2611.14448). Proposition 0.6 there bounds the positive rate in (T) between $\alpha\,\mathrm{cap}(D)/4$ and $\alpha\,\mathrm{cap}(D)$. The question on the card is (T). We prove it directly, without inserting a diverging parameter in a fixed-parameter limit. Our additional result (W) concerns the same infinite-lattice interlacement law. We make no assertion about transferring either limit to a single walk on a finite torus, as studied in [Li, Shi and Xu](https://arxiv.org/abs/2411.16398).

The main point is to first reveal outside pieces of walks and the entrance and exit data for separated boxes. A tangent to the conditional vacancy probability gives a bound by a **linear** statistic of conditional mean occupation times for every realization of these data. For the other direction in (W), we put the entire change of measure in the visible corridors. Its macroscopic Green potential survives averaging, while the conditional law of the hidden pieces is unchanged.

## 2. Finite realization and exact identities

For each $N$ take a finite lattice cube $K$ large enough that all sets, boxes and potential supports used at that $N$ are well inside it. Write $e_A(x)=1_A(x)\Pr_x(S_m\notin A,\ m\ge1)$. Last exit gives $G e_A(z)=\Pr_z(T_A<\infty)$ with $T_A$ the first hitting time including time zero. For singletons abbreviate it to $T_x$. Place independent Poisson numbers of walks at $z$ of mean $u e_K(z)$ and run them forever. For $A\subset K$ the mean number hitting it is $u\langle e_K,G e_A\rangle=u\sum e_A$ by symmetry. Thus avoidance, and by inclusion-exclusion the entire trace law in $K$, are correct. The start points are on the inner boundary of $K$. Attach independent mean-one exponential holding times to each visit. Denote the total time over all walks at $x$ by $L_x$. Expectations without a subscript refer to this original ensemble. For this and any Poisson ensemble used below, increasing trace events on finite sets are positively associated. Indeed, counts of walks of each possible trace on the finite set are independent Poisson variables, and the events are increasing in these counts.

For nonnegative, finitely supported $V$ inside $K$ use $GV$ in operator expressions to mean $G\operatorname{diag}(V)$, i.e. $b\mapsto G(Vb)$. If $\rho=\sup_x\sum_y G(x,y)V(y)<1$, set
$$
 f=(I-GV)^{-1}{\bf1},\quad G^V=(I-GV)^{-1}G,\quad
 Y=\sum_x V(x)L_x,\quad
 \Psi(V)=\log E e^Y=u\langle V,f\rangle .                            \tag{1}
$$
In fact the one-walk exponential moment started at $z$ is $f(z)$ by expanding in time-ordered integrals and using the Markov property. The continuous-time Green kernel is $G$ because holds have mean one. The Poisson formula then gives $u\langle e_K,f-1\rangle$, proving (1) since $G e_K=1$ on the support. In particular $E L_x=u$ on $K$. The change of measure $Z=dQ/dP=\exp(Y-\Psi(V))$ multiplies each walk's intensity measure by its own exponential weight (expand the Poisson series). It dominates the original intensity.

For $x\in K$ the exact vacancy formula is
$$
 Q(x\text{ vacant})=\exp\{-u f(x)^2/G^V(x,x)\}.                     \tag{2}
$$
Indeed $G^V(z,x)$ is expected occupation at $x$ for one walk weighted at each time by the exponential **up to that time**, again by the series. Splitting at the first hit of $x$ gives the weighted first-hit factor $G^V(z,x)/G^V(x,x)$. For the exponential weight of the entire walk on hitting $x$, multiply this factor by $f(x)$. The kernel $G^V=G+GVG+\cdots$ is symmetric. On $K$, $G^V e_K=f$ by the series, proving (2) by the Poisson zero-count formula.

We use the classical Green asymptotic, difference estimate and Harnack inequality for simple walk [Lawler and Limic, Theorems 4.3.1, 6.3.8 and 6.3.9](https://www.math.uchicago.edu/~lawler/srwbook.pdf). In our normalization
$$
 G(0,z)\sim d\,G_{\rm B}(z),\qquad
 G_{\rm B}(x)=\frac{2|x|^{2-d}}{(d-2)|\mathbb S^{d-1}|}.
$$
The latter kernel inverts $-\Delta/2$. For compactly supported bounded $h$, write $G_{\rm B}h$ for convolution. It is bounded and continuous, belongs to $\mathcal D^1$ and $\mathcal E(G_{\rm B}h,F)=\int hF$ with the polarized energy. These facts follow by local integrability of the kernel and its gradient, decay at infinity and the fundamental solution identity.

## 3. The conditional boxes

Fix $0<\delta<1/12$. Tile the lattice by translates of $[0,R)^d$ of period $R=\lceil L^4\rceil$. In each tile form successively smaller cubes $B,A,C$ by trimming respectively $\lfloor\delta R\rfloor,2\lfloor\delta R\rfloor,3\lfloor\delta R\rfloor$ lattice layers on each face of the original tile. Call a tile active if $C$ meets $D_N$. Test $T=D_N\cap\bigcup C$. The limiting volume fraction of cores is $r=(1-6\delta)^d$. The corridors, the complement of **all** outer cubes $B$, have limiting fraction $b=1-(1-2\delta)^d>0$. Constants in box estimates may depend on $\delta$.

For each walk reveal up to the first entrance $a$ in any active $A$, then reveal the exit site $z$ at first exit from its $B$, omitting the intervening path, including its holding times at $a$ and up to but excluding $z$. Repeat from $z$, without recording the elapsed time or number of steps in any omitted piece. Reveal the rest, including corridor holding times. Call the resulting information $\mathcal S$. There are finitely many hidden pieces almost surely by transience. Given $\mathcal S$ these pieces are independent ordinary walks from the recorded entrances conditioned to exit at the recorded sites, with independent original holds. This follows by successively factoring the path probabilities at the two stopping times. Whether another piece occurs is determined from the exit and the future walk. Every visit to $T$ lies in such a piece, which we call a bridge.

Let $\tau$ be exit from $B$, $g_B$ the killed Green kernel and $H_z(y)=P_y(S_\tau=z)$. For a bridge $e=(a,z)$ and $x\in C$,
$$
 p_e(x)=P_a(T_x<\tau\mid S_\tau=z)
 =\frac{g_B(a,x)H_z(x)}{g_B(x,x)H_z(a)}
 \asymp R^{2-d},\quad
 g_B(x,x)=g_0+O(R^{2-d}).                                           \tag{3}
$$
Furthermore its conditional mean time at $x$ equals $p_e(x)g_B(x,x)$, since the expected time times the exit indicator is $g_B(a,x)H_z(x)$. The diagonal estimate follows by subtracting the Green function from the exit. Harnack chains at distance comparable with $R$ from the boundary compare $H_z$ on $A$, uniformly in feasible $z$. For $g_B(a,x)$ the free kernel gives the upper bound. At distance $\epsilon R$ from $x$ with sufficiently small fixed $\epsilon$ the free kernel minus the exit contribution is at least $c R^{2-d}$ by the Green asymptotic. A Harnack chain along the segment to $a$, staying away from $x$ and the boundary by fixed fractions of $R$, gives the lower bound (rounding the segment to lattice sites). The entrance is on the inner boundary of $A$.

We need a uniform **two-site** estimate for distinct $x,y\in C$:
$$
 P_e(\text{hit }y\text{ and avoid }x)\ge c R^{2-d}.                 \tag{4}
$$
Write $u_v=P_a(T_v<\tau)$. The probability of reaching $y$ before both exit and $x$ is at least $u_y-u_x P_x(T_y<\tau)$. From $y$ the probability of exiting at $z$ without hitting $x$ is at least $H_z(y)-P_y(T_x<\tau)H_z(x)$. Each difference is bounded below by a fixed positive fraction of its first term, as follows. The ratios $u_x/u_y,H_z(x)/H_z(y)$ are uniformly bounded by (3) and its proof. When $|x-y|\ge M$ the free hitting probabilities are $O(M^{2-d})$, so choose $M$ sufficiently large. For $0<|x-y|<M$ both ratios are $1+o(1)$ uniformly: apply the interior difference estimate for positive harmonic functions on balls of radius $c_\delta R$ to $g_B(a,\cdot)$ and $H_z$, using also the diagonal estimate for $u$. The free probability of hitting another site is at most $1-1/g_0<1$ by the maximum principle and symmetry on the neighbors of that site. This proves the fractions also for nearby pairs. Multiply the bounds by the Markov property and divide by $H_z(a)$ to obtain (4).

## 4. From rare holes to a uniform linear bound

Let $m$ be the number of bridges in a given active tile and $x\in T$ in its core. Under the original law,
$$
 v_x=P(x\text{ vacant}\mid\mathcal S)=\prod_e(1-p_e(x)),\qquad
 \overline L_x=E(L_x\mid\mathcal S)=g_B(x,x)\sum_e p_e(x).
$$
For a deterministic $0\le\epsilon_R=O(R^{2-d})$ chosen large enough, (3) gives
$$
 v_x\ge \exp(-(1+\epsilon_R)\overline L_x/g_0).                     \tag{5}
$$
Here $L\epsilon_R\to0$. By (4), conditional on missing $x$, each bridge still hits $y$ with probability at least $c R^{2-d}$. Consequently the conditional probability of both vacancies is at most $v_x\exp(-c m R^{2-d})$.

Take arbitrary deterministic weights $0\le w_x\le C_*\ell/(N^2 L)$ on $T$, for fixed $C_*$. Terms at zero weight are defined by continuity. For all sufficiently large $N$ and **all** skeletons,
$$
 P(T\subseteq\mathcal I^u\mid\mathcal S)
 \le\exp\left\{-(1-\eta_R)\sum_{x\in T}
 w_x\big[1-\log w_x-(1+\epsilon_R)\overline L_x/g_0\big]\right\},
 \qquad \eta_R=1/R .                                                \tag{6}
$$
Indeed, for $m\ge C_1R^{d-2}\log R$ with large enough $C_1$, the first two Bonferroni terms and the pair estimate give probability of at least one hole in this tile at least $(1-\eta_R)\sum v_x$ over its tested sites. Apply (5) and $e^{-t}\ge w(1-\log w-t)$. If $m$ is smaller, even one tested site has vacancy probability at least $R^{-C_2}$ by (3), whereas the sum of all positive tangent contributions is at most $O(R^d\ell/N^2)$, smaller than any inverse power of $R$. Thus the same lower bound by tangents holds. Now use $1-x\le e^{-x}$ and conditional independence between tiles. In particular no uncontrolled exceptional probability is added at the scale of the rare event.

## 5. Green averaging and the upper bound on the probability

For a bounded nonnegative Riemann integrable $h$ supported on $D$, and a periodic indicator $M_N$ of the cores or of the corridors, let $\theta$ be its limiting fraction $r$ or $b$ and set $H_N(x)=M_N(x)h(x/N)/\theta$. Then
$$
 N^{-d}\sum H_N\longrightarrow\int h,\qquad
 N^{-2}(G H_N)(x)=d(G_{\rm B} h)(x/N)+o(1)                         \tag{7}
$$
uniformly for $x/N$ in compact sets, with a global uniform bound on the left of the second formula. Indeed the mesh $R/N$ vanishes, so rectangular Riemann sums with these periodic weights converge, by approximation from above and below. In the potential, the region of radius $\epsilon N$ contributes $O_\delta(\epsilon^2+N^{-2})$ by summing the free Green bound over shells. With a continuous cutoff outside that region use the Green asymptotic and uniform continuity of the translated cutoff kernels (a finite uniform net on compact sets suffices). Then send $\epsilon$ to zero. The global bound follows by the same shell estimate and decay.

Consider $q=2L+\ell+\beta,\ c_N=1$ for (W), or $q=2L,\ c_N=\ell$ for (T). Put $u=g_0q$. Whenever $V=\gamma_N c_N H_N/(g_0 N^2L)$ with $\gamma_N\to1$ positive, (7) gives $\rho=O_\delta(c_N/L)$. By (1)
$$
 \frac{\Psi(V)-u\sum V}{a_N c_N^2}
 =\frac{u\langle V,GV{\bf1}\rangle}{a_N c_N^2}+o(1)
 \longrightarrow K(h):=\frac{1}{4\alpha}\int h\,G_{\rm B}h .          \tag{8}
$$
Here $GV{\bf1}$ denotes the potential of the vector $V$. The omitted terms are at most $u(\sum V)\rho^2/(1-\rho)=o(a_Nc_N^2)$. The coefficient is $2d/g_0$ since $q/L\to2$. A fixed multiplier $s>0$ on $V$ multiplies the limiting centered expression by $s^2$.

In (6) choose the core mask, $w_x=c_N H_N(x)/(N^2 L)$, and $V=(1-\eta_R)(1+\epsilon_R)w/g_0$. Take expectations using conditional Jensen,
$E\exp(\sum_{x\in T} V(x)\overline L_x)\le E\exp(\sum_{x\in T} V(x)L_x)$. This gives
$$
 C_N(q)\ge (1-\eta_R)\sum_{x\in T}w_x
 [1-\log w_x-(1+\epsilon_R)q]-(\Psi(V)-u\sum V).
$$
For (W), $1-\log w_x-q=1-\beta-\log(h(x/N)/r)$ at positive weights. For (T) the expression is $1+\ell-\log\ell-\log(h(x/N)/r)$. Use (7) also for $h\log h$ with $0\log0=0$. After $N\to\infty$ and then $\delta\downarrow0$, this proves
$$
 \liminf\frac{C_N(2L+\ell+\beta)}{a_N}\ge
 \int_D h(1-\beta-\log h)-K(h),                                    \tag{9}
$$
$$
 \liminf\frac{C_N(2L)}{a_N\ell^2}\ge\int_D h-K(h).                  \tag{10}
$$

## 6. Choosing the tests

For (W), a nonnegative minimizer $F_*$ exists by truncating below at zero, weak compactness in $\mathcal D^1$, local compactness in $L^2$, almost everywhere subsequence convergence and Fatou. The Sobolev inequality controls local $L^2$. Strict convexity of the energy gives uniqueness. Vary by smooth compactly supported functions in the unrestricted functional. The resulting weak equation gives
$$
 h=1_D e^{-\beta-F_*},\quad F_*=(2\alpha)^{-1}G_{\rm B}h,\quad
 K(h)=\alpha\mathcal E(F_*),\quad \int h F_*=2K(h).                 \tag{11}
$$
In particular $F_*$ has a bounded continuous representative and $h$ is an admissible Riemann test because the boundary has zero volume. Substitution in (9) gives $\int h+K(h)$, the required lower bound on the cost.

For (T), minimize $\alpha\mathcal E(f)+j\int_D(1-f)_+^2$ over $\mathcal D^1$. The same compactness argument with truncation gives $0\le f_j\le1$. The minima increase to $\alpha\,\mathrm{cap}(D)$: smooth competitors give the upper bound, and any weak limiting minimizer along $j\to\infty$ equals one almost everywhere on $D$ by the penalty. Here we use equality of the interior Sobolev capacity and the smooth outer capacity for bounded Lipschitz domains [Li and Shi, (0.1) and Lemma 1.1](https://arxiv.org/abs/2611.14448). With $h_j=2j1_D(1-f_j)_+$ the weak equation gives $f_j=(2\alpha)^{-1}G_{\rm B}h_j$, again continuous and giving admissible tests. The minimum equals $\int h_j-K(h_j)-\int h_j^2/(4j)$ by substitution. Therefore (10), first with each fixed $j$ and then as $j\to\infty$, yields the claimed lower bound in (T).

## 7. Matching bound in the window by a visible tilt

Take $q=2L+\ell+\beta$, $h$ from (11), and $V=H_N/(g_0 N^2 L)$ now with the **corridor** mask of fraction $b$. Keep $\delta$ fixed throughout this step. Because $V$ vanishes throughout every $B$, $Z$ is measurable with respect to $\mathcal S$. In particular the conditional bridge laws and $v_x$ are unchanged. For each $\varepsilon>0$,
$$
 Q(\log Z>(K(h)+\varepsilon)a_N)=o(1).                             \tag{12}
$$
Indeed for any fixed $s>1$, $\log E_P Z^s=\Psi(sV)-s\Psi(V)=(s^2-s)a_N K(h)+o(a_N)$ by (8). Use Markov under $Q$ with exponent $s-1$ sufficiently small.

For $x\in T$ we have uniformly
$$
 f(x)=1+\frac{d}{g_0 L}(G_{\rm B}h)(x/N)+o(1/L),\qquad
 G^V(x,x)=g_0+o(1/L).
$$
The first estimate follows from (7) and the series remainder $O(\rho^2)$. For the second use $G^V-G=G^V V G$. Every supported $y$ is at least $c_\delta R$ from $x$, and $\sum_yG^V(x,y)V(y)=f(x)-1\le\rho/(1-\rho)$. Hence the error is $O_\delta(R^{2-d}/L)$. By (11),
$$
 \frac{u f(x)^2}{G^V(x,x)}
   = q+(4d/g_0)(G_{\rm B}h)(x/N)+o(1)=q+F_*(x/N)+o(1).
$$
Formula (2) and unchanged conditional vacancies therefore give
$$
 E_Q\sum_{x\in T}v_x=(r\int h+o(1))a_N.                             \tag{13}
$$

With $Q$-probability tending to one every active tile has at least $c L R^{d-2}$ bridges. Indeed $m$ dominates its number of distinct hitting walks, a Poisson count with mean at least $u\,\mathrm{cap}_{\mathbb Z^d}(A)$ under $Q$. Summing $G e_A=1$ over $A$ and bounding $\sup_{y\in A}\sum_{x\in A}G(x,y)\le C R^2$ gives capacity at least $c R^{d-2}$. A Poisson lower-tail bound beats the $O(N^d)$ union bound. Hence (3) gives $\max_{\rm tiles}\sum_{x\in T\cap C}v_x\le R^d e^{-c'L}=o(1)$ there. Conditional independence of the boxes and the union bound within each now yield
$$
 Q(T\subseteq\mathcal I^u\mid\mathcal S)
    \ge\exp\{-(1+o(1))\sum_{x\in T}v_x\}.
$$
By Markov applied to (13) a set of skeletons of probability bounded away from zero under $Q$ has $\sum v_x\le(r\int h+\varepsilon)a_N$. Intersect with the preceding high-probability event and the good event in (12). **All** these restrictions are $\mathcal S$-measurable, so integrating the last conditional bound against $Z^{-1}dQ$ on the intersection gives
$$
 \limsup -a_N^{-1}\log P(T\subseteq\mathcal I^u)
 \le K(h)+r\int h+2\varepsilon.
$$
By association under $P$, the probability of covering all of $D_N$ is at least that of covering $T$ times $(1-e^{-q})^{|D_N\setminus T|}$. The latter factor costs $((1-r)|D|e^{-\beta}+o(1))a_N$ by periodic averaging. Send $\varepsilon\downarrow0$ and then $\delta\downarrow0$ to finish (W).

## 8. Matching bound at the transition

This direction also follows from Li and Shi, Proposition 0.6. For completeness take a smooth capacitary test $\varphi=1$ near $D$ and let $J$ contain all lattice points within distance $\kappa N$ of $ND$ for sufficiently small fixed $\kappa>0$, taking exactly this neighborhood so that $\varphi(\cdot/N)=1$ on $J$. Its equilibrium measure is supported on the inner boundary, at distance at least $c N$ from $D_N$. The lattice Dirichlet principle and Riemann sums give
$$
 \mathrm{cap}_{\mathbb Z^d}(J)\le
 \langle\varphi(\cdot/N),(I-P_{\rm rw})\varphi(\cdot/N)\rangle
 =N^{d-2}(\mathcal E(\varphi)/d+o(1)),
$$
where $P_{\rm rw}$ is the one-step transition kernel (also [Li and Shi, (1.3)–(1.4)](https://arxiv.org/abs/2611.14448)).

Set $q=2L,\ t=\ell/(4L),\ V=t e_J$. Then $\rho=t$, $f=1/(1-t)$ on $J$, and $\Psi(V)=u\,\mathrm{cap}_{\mathbb Z^d}(J)t/(1-t)$ from (1). As in Section 7, $G^V(x,x)=g_0+O(tN^{2-d})$ on $D_N$. Formula (2) yields exponent $2L+\ell+o(1)$ uniformly there, since $L t^2=o(1)$. Each vacancy probability under $Q$ is thus $(1+o(1))/(N^2 L)$. For the full cover event $E$ association gives $Q(E)\ge\exp(-O(a_N))$. Hölder's inequality for fixed $s>1$ gives
$$
 -\log P(E)\le \frac{s}{s-1}(-\log Q(E))+
 \frac{\Psi(sV)-s\Psi(V)}{s-1}.
$$
The last term is $u\,\mathrm{cap}_{\mathbb Z^d}(J)s t^2/[(1-t)(1-st)]$. Dividing by $a_N\ell^2$ gives limsup at most $s\alpha\mathcal E(\varphi)$. Send $s\downarrow1$ and take the infimum over $\varphi$. This proves (T).
