# A shrinking radius error for the point-source activated random walk

## 1. Statement and scope

Fix $d\ge2$ and $0<\lambda<\infty$. Use rate-one simple symmetric walks on $\mathbb Z^d$, sleep rate $\lambda$ when alone, and instantaneous waking upon arrival. Start with $n$ actives at zero and no other particles. Write $R=n^{1/d}$, $\rho=\zeta_c(d,\lambda)$ for the Poisson fixation threshold, $\omega_d$ for the unit ball volume, and
$$
 b=(\omega_d\rho)^{-1/d},\qquad
 \kappa=1/(3d+6),\qquad e(s)=(\log s)^{-\kappa},\qquad \eta=e(R).
$$
Here $B_r$ means the lattice points of the Euclidean ball of **radius** $r$. Let $A_n$ be all sites visited, including the origin, and $u$ count departures before stabilization.

**Theorem.** For some $c,C>0$ and all sufficiently large $n$, except with probability at most $\exp(-c R\eta)$,
$$
 B_{(b-C\eta)R}\subset A_n\subset B_{(b+C\eta)R},\qquad
 \min_{x\in B_{(b-C\eta)R}} u(x)\ \ge c\eta^2R^2.                 \tag{1}
$$
All constants may depend on $d,\lambda$. This implies the two inclusions of PC-7374 at every fixed relative volume error with $\zeta_a=\rho$. It also gives eventual almost sure inclusions by summability, for any coupling across $n$. Closed or open boundary conventions give the same bounds on enlarging $C$.

**Priority.** This is a quantitative answer to Levine and Silvestri [LS, Conjecture 1]. Shmalo [S, Theorem 2] already states the ball law at fixed relative errors and the weak sleeper limit assuming stationary cube convergence (C), stated in [D, Theorem 1]. We make no claim to the qualitative limit or to its center. The new objective is a specified shrinking relative error, related to [S, Open question 2]. The order of the true fluctuations is unresolved. The probability bound here need not improve the earlier tails at fixed error.

We use the stationary part of the earlier submission [Q, §§2–4], a proposed proof available at the pinned link below. We restate exactly the input and do not assume the submissions have been externally certified. The proof also works as a transfer theorem with that input as a hypothesis. We use the local saturation, independent continuations and empty-cube crossing ideas of [S, §§3,5]. The main change is a discrete comparison at **two different densities**, after cancelling the singular source. Adding the whole density error to an odometer at a quadratically tangent edge would lose a square root in the radius.

## 2. Finite estimates

Kill on exit from the integer cube $D=[-M,M]^d$, $M=\lceil 4(b+1)R\rceil$. Use the same notation $u$ for the killed counts until the coupling at the end. Write $s$ for final sleeper indicators, $P$ for the killed walk matrix, $A=I-P$, $G=A^{-1}$. Functions have zero exterior values when acted on by $A$. Put
$$
 a=nG\delta_0,\qquad h=Gs,\qquad U=a-h,\qquad E=R^{7/4}.
$$
In particular $0\le h\le C R^2$ by the exit time estimate, which follows from projecting on one coordinate or stopping $|X_k|^2-k$. We will use $0<\rho<1$ and the following input from [Q]. For the stationary mass $S_m$ of a wired side-$m$ cube, at any fixed $0<\alpha<1$ and large $m$,
$$
 \Pr\{|S_m/m^d-\rho|>C_\alpha e(m)\}\le \exp(-m^{d-\alpha}).    \tag{2}
$$
All cubes below consist of consecutive lattice coordinates. Side counts lattice sites.

**Pointwise comparison.** Except with probability $\le\exp(-c R^{3/2}/\log R)$, at all sites,
$$
 |u-U|\le C R^{-1/4}(a+R^2),\quad U\ge-CE,\quad
 |u-U|\le CE\ \text{if } a\le C_0R^2,\quad u\ge R^2\ \text{if }a>C_0R^2. \tag{3}
$$
Here $C_0$ is sufficiently large and fixed. Indeed, supply each label with a full independent walk to exit. Its steps are revealed as used, independently of sleep. The total occupation counts before each step minus the unused tails starting at surviving sites give $u$. The full sums have means $a$. Given the stabilization history, the tails are independent and have total means $h$, by fresh increments. Apply concentration separately.

At $x$, one summand is zero or geometric on positive integers with mean $g=G(x,x)$ conditional on a hit. We have $g\le C\log R$ from the killed continuous-time kernel. Up to $R^2$ use the free bound $C(1+t)^{-d/2}$ from Fourier inversion, and thereafter split the time in halves and multiply the free bound by $Ce^{-ct/R^2}$ from the exit tail. The latter follows by iterating Markov's inequality on the mean bound. For a summand $Y$, the geometric tail gives $\mathbb E[(Y/g)^2e^{cY/g}]\le C\mathbb E Y/g$. Taylor expansion gives a log moment generating function for $(Y-\mathbb EY)/g$ bounded by $C\theta^2\mathbb E Y/g$ for $|\theta|\le c$. Taking $\theta$ of either sign of order $R^{-1/4}$ gives error at most $C R^{-1/4}(\text{mean}+R^2)$ with exponent at least $cR^{3/2}/g$. Sum the two failure bounds and take a union over sites. Nonnegativity of $u$ and the bound on $h$ give the other assertions. The total number of jumps is at most $C n R^2$ except with probability $e^{-cn}$ by the full walk lifetime bound and independence.

**Local estimate.** Use an odd $m\asymp R^{3/4}$. Except with probability at most $\exp(-R^{5/4})$, simultaneously on every side-$m$ cube $J\subset D$,
$$
 \bar s_J\le \rho+C_1\eta,\qquad
 \min_J u\ge E\quad\Longrightarrow\quad \bar s_J\ge\rho-C_1\eta, \tag{4}
$$
with a bar denoting the mean on a cube. Take $C_1>0$.

Here are details ensuring that the tolerance can shrink in [S, Lemma 9]. With site stacks, replay a cube by advancing all actual imports and killing exports. This works by the abelian least-action property. The real internal instructions can be run with these arrivals advanced, and the output is stable. Equivalently, at each site with total input $j\ge1$, the number of jumps is $j-\xi(j)$, with $\xi(j)$ the bit for a sleep instruction before jump $j$ after jump $j-1$. This nondecreasing response and iteration from zero give the least balance [Q, §2]. Imports are random and can depend on the stacks. On the total jump cap there are at most $\exp(C m^{d-1}\log R)$ possible import vectors per cube. Use a union over deterministic trials.

In a fixed trial route excess over one first, using jumps with company until at most one active remains per site. The unused stacks are fresh. The final mass is stochastically bounded above by stationary mass by adding particles at the holes in this residual input and using stochastic mass order [Q, §2]. One active everywhere gives stationarity. If at most $\eta m^d$ holes remain, stabilize the residual and then add the missing actives. The augmented result has stationary law and additions increase the total by at most the number added. If more holes remain, each such site has sent no jump during excess routing. The high-activity premise then forces at least $\eta m^d E$ jumps in the residual process with at most $m^d$ particles. This costs at most $e^{-c m^d}$ since $\eta E/m^2\to\infty$, using the same lifetime argument. Apply (2) with $\alpha=1/4$. The exponent $m^{d-1/4}$ absorbs the import cost and the polynomial number of cubes, since $3(d-1/4)/4>5/4$ for $d\ge2$. This proves (4). The two constructions of the random process in (3) and (4) give the same joint law of counts and final states, so their failure probabilities can be added.

## 3. Deterministic potentials with matched sources

For $t\in[\rho/2,3\rho/2]$, set
$$
 r_t=(n/(t\omega_d))^{1/d},\qquad W_t=G(n\delta_0-t\,1_{B_{r_t}}).
$$
We need the following estimates, uniform over these $t$:
$$
\begin{aligned}
 W_t(x)&\ge c(r_t-|x|)_+^2-C R\log R,\\
 |W_t(x)|&\le C\big((r_t-|x|)_+^2+R\log R\big)
       &&(|x|\ge r_t/2),\\
 a(x)&\le C R^2 &&(|x|\ge r_t/2).
\end{aligned}                                                       \tag{5}
$$

We give details of the discretization. For the full-lattice operator take a fundamental solution $F$ satisfying
$$
 F(x)=\Phi(x)+O(|x|^{-d}),\qquad
 \Phi(x)=
 \begin{cases}
  2|x|^{2-d}/((d-2)\omega_d),&d>2,\\
  -(2/\omega_2)\log|x|,&d=2
 \end{cases}\qquad (x\ne0).
$$
A constant in $F$ is chosen in dimension two. To verify this, invert the multiplier $1/(1-d^{-1}\sum_i\cos\theta_i)$ on the Fourier torus with normalized measure, subtracting the value of the exponential at zero frequency (use $e^{ix\cdot\theta}-1$) when $d=2$. Subtract the periodization of $2d\, e^{-|\theta|^2}/|\theta|^2$ inside the integral. The remaining function has derivatives of order $k$ bounded by $C_k|\theta|^{-k}$ near zero by Taylor expansion. Its nonconstant Fourier coefficients are $O(|x|^{-d})$. On smooth dyadic annuli of radius $h$, integration by parts in a largest coordinate gives $C h^d(1+h|x|)^{-d-1}$, which sums to the claim, including the smooth remainder. The subtracted term gives
$$
 2d\int_1^\infty (4\pi v)^{-d/2}
     \big(e^{-|x|^2/(4v)}-1_{\{d=2\}}\big)\,dv.
$$
For $d>2$ extend to zero at exponentially small error for large $|x|$. For $d=2$ differentiation in the radius gives $-2(1-e^{-|x|^2/4})/(\pi |x|)$. This proves the stated normalization after adjusting a constant. In $d>2$ the full kernel is strictly positive, also seen by integrating the continuous-time walk probabilities.

Uniformly up to and including the exterior neighbours of $D$,
$$
 \sum_{y\in B_{r_t}} F(x-y)=\int_{|z|\le r_t}\Phi(x-z)\,dz+O(R\log R).
$$
Indeed the kernel remainder sums to $O(\log R)$. For centered unit cells the integral error away from $x$ is bounded by summing $C|x-y|^{1-d}$, giving $O(R)$, and the bounded number of near cells have finite singular integrals. The leftover shell of bounded thickness has volume $O(R^{d-1})$. For $d>2$ its intersection with a ball of radius $h\ge1$ has volume $\le C h^{d-1}$ by splitting the shell according to the largest signed coordinate and projecting off that coordinate. Dyadic summation bounds its potential by $O(R)$. For $d=2$ use integrability near zero and a logarithmic bound elsewhere.

The continuum difference $n\Phi(x)-t\int_{|z|\le r_t}\Phi(x-z)\,dz$ vanishes for $|x|\ge r_t$ by the harmonic mean value identity and continuity. At $0<r=|x|<r_t$ it is
$$
 \int_r^{r_t}2\big(n/(\omega_d v^{d-1})-tv\big)\,dv,                \tag{6}
$$
by radial integration of $-\Delta/(2d)$. It dominates $t(r_t-r)^2$ and is bounded above by $C(r_t-r)^2$ for $r\ge r_t/2$. The discrete free difference has the same forcing in $D$ as $W_t$, and is $O(R\log R)$ on exterior neighbours. The harmonic correction is bounded by the same amount by the maximum principle. On $|x|\ge\epsilon R$ for fixed $\epsilon>0$, the point-source kernel error contributes only $O_\epsilon(1)$. This also gives the last assertion of (5) from $a=W_t+tG1_{B_{r_t}}$.

For $|x|\le\epsilon R$, $d>2$, use $F(x)\ge c(1+|x|)^{2-d}$ while the cloud potential is at most $C R^2$. In $d=2$ use $F(x)\ge -(2/\pi)\log(1+|x|)-C$. Scaling the integral gives $-(2/\pi)n\log R+O(R^2)$ for the cloud including its factor $t$. In both cases sufficiently small fixed $\epsilon$ gives $W_t\ge cR^2$ there. This proves (5) even at zero.

**Oscillation after cancellation.** Write $Z_t=U-W_t=G(t1_{B_{r_t}}-s)$. Then
$$
 |Z_t(x+e_i)-Z_t(x)|\le C R                                            \tag{7}
$$
including edges to the zero boundary. Indeed the forcing is bounded and $\|Z_t\|_\infty\le CR^2$. Extend both sides of the Poisson equation oddly across each zero boundary plane, periodically to the lattice. The equation holds on the planes by cancellation. For the free continuous-time walk semigroup $K_v$ and extended forcing $f$, write $Z_t=K_{R^2} Z_t+\int_0^{R^2}K_v f\,dv$. The $\ell^1$ distance of the kernel to a one-step translate is $O((1+v)^{-1/2})$. The coordinates are independent and each marginal is symmetric unimodal by approximation with convolutions of lazy symmetric three-point laws (mixtures of centered discrete uniforms). Thus its translation distance is twice the peak, bounded by one-dimensional Fourier inversion. This is the smoothing estimate also used in [M, §2]. Integrating gives (7). Applying it directly to the uncancelled point source would be unjustified.

## 4. Comparing at two densities

Use (3) and (4). For a function $Z$ put $\bar Z(x)$ equal to the moving average over the side-$m$ cube centered at $x$, where it fits in $D$. By (7) the average of $Z_t$ differs from every value in this cube by at most $CRm\le CE$. At centers with all neighbouring averages defined, $A$ commutes with averaging. On the outer layer of allowed centers $|\bar Z_t|\le CE$ by (7) and the zero boundary.

Take $t_+=\rho+2C_1\eta$. At every center with cube contained in $B_{r_{t_+}}$, $A\bar Z_{t_+}\ge C_1\eta>0$ by (4), so a minimum cannot occur there. In any other cube there is a point outside the ball. There $W_{t_+}\le CR\log R$ by (5) and $U\ge-CE$ by (3). Thus every moving average is at least $-CE$ and
$$
 U\ge W_{t_+}-CE.
$$

Take $t_-=\rho-2C_1\eta$. If the maximum of $\bar Z_{t_-}$ exceeds $K E$ for a sufficiently large fixed $K$, it is an interior maximum. Everywhere in that cube $U\ge(K-C)E$ by (5),(7). Increasing $K$, (3) gives $u\ge E$ throughout, so (4) gives
$$
 A\bar Z_{t_-}\le t_--(\rho-C_1\eta)<0,
$$
impossible at a maximum. This uses only the upper bound one for the fraction of the cube in the comparison ball, including cubes straddling the sphere. Hence $U\le W_{t_-}+CE$. The averages in both arguments control every site since every site belongs to some admissible cube.

Now $r_{t_\pm}=bR+O(\eta R)$. By (3),(5) and $\eta^2 R^2/E\to\infty$, for sufficiently large $C_2$,
$$
 \min_{|x|\le (b-C_2\eta)R}u(x)\ge c\eta^2 R^2,
 \qquad \sup_{x\in D,\ |x|\ge (b+C_2\eta)R}u(x)\le CE.            \tag{8}
$$
Large values of $a$ in the first assertion use the last alternative in (3).

## 5. From small counts to no visits

We apply [S, Lemma 13] at a shrinking relative scale. For a side-$l$ cube free of initial particles, the event of a visit to its central fourth **and** at most $\gamma l^2$ jumps per exterior neighbour has probability at most $C e^{-cl}$ for some fixed $\gamma,c>0$. This finite estimate is uniform in the host and the exterior input. It does not invoke a stationary density hypothesis. For clarity, here is the supporting argument of [S, Lemmas 11–13].

* On a finite host, write $T$ for the number visited and $S$ for the final mass. Put $p=\lambda/(1+\lambda)$ and $q=1-p$. For deterministic active input and $0<z<1$,
$\mathbb E[z^S(q+pz)^{-T}]\le1$.
Color sites red independently with probability $1-z$ and ask for no final red sleeper. On this event suppressing sleep at red sites leaves the original counts a solution of the balance equations. By monotonicity the least counts agree. Given the suppressed run and the colors, a necessary condition is a zero bit at the final positive input of every visited red site, with probability $q^J$ if $J$ such sites were visited. In the suppressed run reveal the color on first visit. Each new factor $q^{1_{\rm red}}/(q+pz)$ then has mean one. Padding the product to the host size proves the bound. Taking $z$ near one gives $\Pr(T\ge k,S\le pT/2)\le e^{-ck}$.
* For independent Poisson inputs of sufficiently small means $\le\alpha$, a visited component at a specified point has probability $\le Ce^{-ck}$ of size at least $k$. Indeed a connected component of size $j$ touches at most $C_d(1+j/L)$ tiles of fixed side $L$ by breaking a tree traversal into segments of length $L$. The possible connected tile sets containing the point number at most $\exp(C_d(1+j/L))$ by tree traversal on the tile lattice. Restrict the host to such a union. The component can still be stabilized there as it exchanges no particles with other visited components. For $j\ge L$ the expected input in that union is at most $C_d\alpha L^{d-1}j$. Choose $L$ large to absorb the counting cost into the preceding exponential, then $\alpha$ small so the chance of input above $pj/2$ is at most $e^{-j}$. Sum over $j$.
* By replay, bound the imports into the empty cube by $\lceil2d\gamma l^2\rceil$ at each inner boundary site. For the isolated cube matrix $P_l$ put
$$
 g(x)=\alpha\sum_F(\lfloor l/6\rfloor-\operatorname{dist}(x,F))_+^2,\quad
 B=1_{\partial_{\rm in}}(I-P_l)g,\quad w=B-(I-P_l)g
$$
with $F$ running over faces, distance zero on a face. Second differences give $0\le w\le\alpha$ in the interior and $w=0$ on the boundary. There $B\ge c_d\alpha l^2$ from the missing neighbour, with other differences of size $O(\alpha l)$. Independent Poisson loads of means $B$ dominate the deterministic test except with probability $C l^{d-1}e^{-cl^2}$ for small $\gamma$. Route these labels ignoring sleep and stop on each arrival at $x$ with probability $w(x)/(w(x)+g(x))$, stopping also at zero denominator. This is an acceptable prefix, so subsequent stabilization bounds the legal jumps from above by least action. The mean arrival vector is $g+w=B+P_l g$ by transience and symmetry. Consequently the means of jumps and stops are $g$ and $w$. Poisson splitting gives independent stop counts, with fresh instructions for stabilization. No prefix jump occurs in the central third, and the support of $w$ is at distance at least $cl$ from it. A central-fourth visit requires a jump in the central third. In the residual system this requires a component of size at least $cl$. The preceding bound and a union over sites prove the crossing estimate.

Finally take side $l\asymp\eta R$, odd. Place a cube centered at every lattice site within distance one of the sphere of radius $(b+(C_2+4\sqrt d)\eta)R$, using $l\le 2\eta R$. All exterior neighbours of these cubes lie in the low-count region of (8), and $CE<\gamma l^2$ eventually. The union over polynomially many centers costs at most $e^{-c'\eta R}$. Any path from the origin beyond this layer must visit one of the centers. Thus with the asserted high probability there is no such path, including to the killing boundary. The killed and unrestricted systems then coincide. For existence of the unrestricted stabilization, the first bullet alone applied at fixed $n$ to growing cubes makes escape probabilities summable, since escape requires a path whose length diverges and $S\le n$. This completes (1).

## Sources

- [LS] L. Levine and V. Silvestri, [Universality Conjectures for Activated Random Walk](https://arxiv.org/abs/2306.01698), §2.
- [S] Y. Shmalo, [Density, aggregate shape and relaxation for activated random walk](https://doi.org/10.5281/zenodo.25160414), v2, Theorem 2, Lemmas 9 and 11–13, Open question 2.
- [D] Y. Shmalo, [The density and hockey-stick limits for activated random walk on lattice cubes](https://doi.org/10.5281/zenodo.25160335), v2, Theorem 1.
- [Q] D. Titov, [Physics Commons 5253](https://github.com/OpenRSI-Foundation/physics-commons/issues/5253), [pinned cube proof](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md), §§2–4, also included as [stationary-input.md](stationary-input.md).
- [M] D. Titov, [Physics Commons 5254](https://github.com/OpenRSI-Foundation/physics-commons/issues/5254), [pinned ball mixing proof](https://github.com/DTitovAI/physics-commons-research/blob/ec4a8d1bd727d82f1042c112474999a1ce8a96b9/pc-7381-ball-window/proof.md), §2.
