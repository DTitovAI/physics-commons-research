# The probability of missing a site in wired activated random walk

## 1. Geometry and statement

Let $V$ be a lattice ball of radius $R$ about the origin, or the cube $[1,L]^d$ in $\mathbb Z^d$, $N=|V|$, $d\ge2$. Take $n=\lfloor tN\rfloor$ independent uniform active starts, sleep rate $0<\lambda<\infty$ and fixed $t>\rho$, where $\rho=\rho_{\rm FE}$ is the Poisson fixation threshold. Write $F_V$ for the probability that at least one site never holds an active particle, counting initial occupation as a visit. The walk is killed at the first step outside. Define
\[
 G=(I-P)^{-1},\quad g_x=G(x,x),\quad h_x=\sum_y G(x,y),\quad
 J_x(y)=G(x,y)/g_x,\quad A_x=h_x/g_x,\qquad A_*=\min_x A_x .
\]
Here $P$ is the substochastic simple walk kernel. Symmetry and the strong Markov property give $J_x(y)=\Pr_y(H_x<\tau)$, allowing a hit at time zero. The exit time $\tau$ is measured in steps, or in continuous time with jump rate one when using the heat kernel. Both conventions give the same Green matrix.

**Theorem.** On balls in every dimension $d\ge2$ and on squares,
\[
                \log F_V=-(t-\rho+o(1))A_* .                       \tag{1}
\]
On balls $A_*\asymp R$. On squares
\[
 A_* \sim \frac{3}{3\pi-8}\log L,\qquad
 F_V=L^{-3(t-\rho)/(3\pi-8)+o(1)} .                               \tag{2}
\]
On cubes in dimensions $d\ge3$, $\liminf F_V>0$ at **every** fixed finite $t>0$. In dimensions $d\ge4$, $F_V\to1$.

Thus the universal coverage question has different answers for balls, squares and higher-dimensional cubes. The additional sufficient rate for the mixing application holds on balls. It fails as a universal requirement even on squares. Section 7 gives the precise scope. In particular the statement about density above one on the card needs a geometric qualification.

**Prior work and inputs.** Hoffman, Johnson, Junge and Meisel (HJJM), Theorem 1.2 and Section 1.3, motivate this particular coverage question. Shmalo's ball and cube papers and the earlier PC-7381 result already give mixing bounds. In particular the common-stack success event in Section 7 of the wired-cube paper forces a visit everywhere in a shifted stabilization having the required law, and the same implication is available on balls. The bounded hitting mass near three faces is also in Shmalo's work. No priority is claimed for these observations or for a mixing time. The contribution here is a matching logarithmic asymptotic for the *actual miss probability*, including its square constant, and the obstruction for the stated rate.

We use two preprint results of Shmalo with the following hypotheses. Theorem 1 of *The density and hockey-stick limits* gives the stationary cube limit $\rho$. This is hypothesis (C) of *Density, aggregate shape and relaxation*. By its Theorem 1, for a killed cube $D$ of volume $v$, at each fixed tolerance the following two deviations have probability at most $C e^{-cv}$ for large $v$:
* stationary mass differs from $\rho v$ by more than that tolerance times $v$,
* mass from $\lfloor qv\rfloor$ independent uniform all-active starts differs from $\rho v$ by that much, for fixed $q>\rho$.

Cubes have vanishing boundary fraction. Batching the uniform additions from empty gives the same law as simultaneous starts. Only these fixed-tolerance bounds enter the proof. PC-12562 motivates the growing tile calculation. We use the two preprints directly. No density input is needed for the negative result in Section 6.

## 2. Continuing paths after stabilization

Preassign independent full simple walk paths to exit to the labels. Reveal the next increment only upon a jump. Use independent clocks for updates and choose moving labels without consulting unused increments. This realizes the required dynamics. The full paths are finite almost surely and bound the actual jumps. Stabilization occurs almost surely. Given the stopped history, the unused parts of the surviving labels are independent walks to exit from the occupied sites. This follows by conditioning on every finite exploration transcript of the discrete update chain. In particular one may not first condition on absence of a hit by the *full* paths.

Write $s_y$ for the terminal bits, $M_x$ for the event of no actual visit to $x$, and $0<\theta\le1$. Mark each label independently with probability $\theta$, independently of the evolution. No marked full path hits $x$ with probability $(1-\theta A_x/N)^n$. On $M_x$ all hits would occur in the unused tails, so
\[
 \mathbb E\left[{\bf1}_{M_x}\prod_y(1-\theta J_x(y))^{s_y}\right]
 \ \le\ (1-\theta A_x/N)^n .                                      \tag{3}
\]
Take a factor of one at a vacant site, including at $x$ on $M_x$. The left side is the probability of the intersection of actual avoidance with marked full-path avoidance. **At $\theta=1$ this is equality**, since avoidance by all full paths implies $M_x$. For smaller $\theta$ the reverse implication for marked avoidance fails. We will need both the equality and the one-sided version.

## 3. Actual terminal density on a mesh of tiles

Tile the lattice by disjoint cubes of side $\ell$. Take $\ell=\lceil R^{2/3}\rceil$ on balls and $\ell=\lceil(\log L)^2\rceil$ on squares. For any fixed $\delta>0$, except on an event of probability at most $C_\delta e^{-c_\delta\ell^d}$, every whole tile $D\subset V$ satisfies
\[
                      \left|\sum_D(s_y-\rho)\right|\le\delta |D|.   \tag{4}
\]

Here are the details justifying the lower estimate despite random returns. Use independent site stacks, equivalent in law to the label construction. In the abelian representation, between jumps a site can try to sleep, unsuccessfully if there is company. After $j\ge1$ total inputs its locally stabilized number of jumps is $j-\xi(j)$ with $\xi(j)$ indicating a sleep in the gap before its $j$th arrow. This response is nondecreasing. Advancing all actual cross-tile inputs to time zero and killing exports reproduces the tile's evolution in final counts. The original internal moves are legal with arrivals advanced, and commuting additions with the local moves preserves the final state. This is the replay of Shmalo, Lemma 5, and the subinterval argument of Johnson, Junge and Meisel.

For any **fixed** import vector the killed tile mass stochastically dominates the mass with the original inputs only and is dominated by stationary mass. For the first comparison force the extra particles to exit ignoring sleep, then stabilize the original all-active input with fresh stacks. The acceptable procedure has at least the legal number of exits. For the other comparison augment to one or more actives everywhere and route excess out with company, leaving one per site on fresh stacks. These are total-mass comparisons only. Given the number of original starts in a tile they are independent uniform there. Except with probability $e^{-cv}$ the number is at least $\lfloor qv\rfloor$ for a fixed $\rho<q<t$, by the binomial lower tail. The two estimates in Section 1 now apply for a fixed import vector.

Set $D_0=R$ or $L$. The full walk exit time has worst-case mean $O(D_0^2)$ by stopping squared displacement, so it has a geometric tail on that scale by iteration. Except with probability $C e^{-c D_0^{d+1}}$ all $n$ full paths have length at most $D_0^{d+4}$. Consequently the actual jump count exceeds $K=\lceil D_0^{2d+5}\rceil$ with at most this probability for large $D_0$. This bound on actual jumps transfers to the stack realization. The number of possible boundary import vectors per tile on the cap is at most $(1+K)^{C_d\ell^{d-1}}$. Its logarithm and the logarithm of the number of tiles are $o(\ell^d)$. A union bound proves (4) without conditioning tile stacks on realized imports. Only (4), a terminal event, is used with (3).

## 4. Smoothing the entire Green row

Use the continuous-time killed walk. Write $r=1+R-|x|$ on the ball and let $a\le b$ be the two sorted distances in lattice steps to the nearest exterior coordinate lines on the square. The following estimates are the ball and square geometry in Shmalo, *Mixing on cubes and conditional cutoff*, Lemma 4 and the proof of Corollary 3:
\[
\begin{array}{lll}
\text{ball:}& h_x\asymp Rr,\quad g_x\le Cr,&
     \mathbb E_x(\tau\wedge T)\le Cr\sqrt{T},\\
\text{square:}& h_x\ge cab(1+\log(L/b)),\quad g_x\le Ca,&
     \mathbb E_x(\tau\wedge T)\le Cab(1+\log T).
\end{array}                                                       \tag{5}
\]
Here $T\ge1$. For clarity, the ball lifetime follows by stopping squared norm minus time and, within one step of the boundary, first stepping inwards along a largest coordinate. The diagonal bound follows by telescoping the zero-extended Green column to the exterior and using its edge energy $2d g_x$ along a path of length $O(r)$ or $a$. For any unit projection of the free displacement, the probability of staying below $r$ up to time $u$ is at most $Cr/\sqrt u$ for $r\ge1$. Stop on leaving $(-\sqrt u,r)$. The stopped variance identity and unit overshoot bound give mean stop time at most $d(\sqrt u+1)(r+1)$ and lower exit probability at most $(r+1)/\sqrt u$. Use the outward projection for the ball. On a square at times $1\le u\le L^2$ the survival probability is comparable to
$\min(1,a/\sqrt u)\min(1,b/\sqrt u)$ by independent coordinates. The upper bound follows from the same projection test for each coordinate at all times. For the lower bound restrict each coordinate to an interval of length $\lfloor\sqrt u\rfloor$ with the start as central as possible. The sine ground state bounded by one, propagated up to $u$, gives the corresponding factor times a constant. Integration gives (5).

Take $T=R^{3/2}$ on balls and $T=(\log L)^8$ on squares. Thus $\ell=o(\sqrt T)$ and $\mathbb E_x(\tau\wedge T)=o(h_x)$ uniformly. For the square use (5) if $b\le\sqrt L$ and the trivial upper bound $T$ otherwise. For the free heat kernel $k_T$, zero extend $J=J_x$ and put $\widetilde J=J*k_T$. Then
\[
 \|J-\widetilde J\|_1=o(A_x),\quad
 \|\widetilde J\|_\infty\le C A_x T^{-d/2},\quad
 \|\widetilde J(\cdot+e_i)-\widetilde J\|_1\le C A_x/\sqrt T .       \tag{6}
\]
Indeed continue the killed path freely. Convolution changes the occupation interval $[0,\tau]$ to $[T,\tau+T]$ in expectation by independent increments at deterministic times. The first norm is bounded by $2\mathbb E_x(\tau\wedge T)/g_x$, as in PC-7381, Section 2. The free kernel factors over coordinates. The one-coordinate peak is $O(T^{-1/2})$ by Fourier integration of $\exp[-(T/d)(1-\cos u)]$. Its translate difference in $\ell^1$ is twice the peak by symmetry and unimodality. The latter follows by approximating the law by repeated convolutions of symmetric unimodal three-point laws, since centered discrete uniform laws and their mixtures preserve unimodality under convolution.

Replace $\widetilde J$ by its average on each tile. The total $\ell^1$ error is $O(\ell A_x/\sqrt T)$ by averaging coordinate by coordinate and telescoping differences. Tiles meeting both $V$ and its complement carry $o(A_x)$ total weight. Indeed the free kernel from any starting point assigns their union probability $O_d(\ell/\sqrt T)$. For a square this follows from the boundary strips. For a ball the shell of width $C_d\ell$ can be split by the sign and index of a largest absolute coordinate. For fixed other coordinates its section there has length $O_d(\ell)$, since the radial derivative in that coordinate has magnitude at least $1/\sqrt d$. Use independence and the marginal peak. Consequently (4) gives, simultaneously at all sites,
\[
                |\langle J_x,s\rangle-\rho A_x|
                     \le(\delta+o(1)) A_x .                       \tag{7}
\]
The averaging is on the whole lattice, so dropping exterior tiles uses the fact that $J$ was zero outside $V$.

On balls $cR\le A_*\le CR$ by (5) and a site on an axis at depth at most two. On squares $A_*\asymp\log L$ by (5) and the corner lifetime estimate below. For each fixed $K_0$, when $A_x\le K_0 A_*$,
\[
 \sum_y J_x(y)^2\le\|J-\widetilde J\|_1+
                  A_x\|\widetilde J\|_\infty=o(A_x).               \tag{8}
\]
Here $A_*T^{-d/2}=o(1)$ and $J\le1$.

## 5. Squeezing the miss probability

Write $B$ for the success of (4) and $b_0=\Pr(B^c)$. The scales give $b_0=\exp[-\omega(A_*)]$ as an upper bound. At a minimizing site, equality in (3) and $1-u\le e^{-u}$ give
\[
 (1-A_*/N)^n\le b_0+\Pr(M_x)\exp[-(\rho-\delta-o(1))A_*].
\]
The left side is $\exp[-(t+o(1))A_*]$ since $A_*/N\to0$. This proves the desired lower bound on $F_V$ as $\delta\downarrow0$.

For an upper bound take a fixed $\theta<1$. Since
$\log(1-\theta u)\ge-\theta u-C_\theta u^2$ on $[0,1]$, (3), (7) and (8) give
\[
 \Pr(M_x\cap B)\le
       \exp[-(\theta(t-\rho-\delta)-o(1))A_x]\qquad(A_x\le K_0 A_*).
\]
For **all** sites use instead $\log(1-\theta u)\ge u\log(1-\theta)$ and choose a sufficiently small fixed $\theta>0$. For every $0<\delta<(t-\rho)/4$ this gives $\Pr(M_x\cap B)\le e^{-c A_x}$ for large sizes with $c>0$ independent of $\delta$.

On balls $\log N=o(A_*)$, so the far group is negligible for sufficiently large fixed $K_0$. On squares, $A_x\ge cb\log L$ for $b\le\sqrt L$ and $A_x\ge c\sqrt L$ otherwise. There are at most $8b$ sites at a given $b$. Thus the group $b>M$ costs at most $C_M L^{-c'M}+L^2 e^{-c'\sqrt L}$ on $B$. Take $M$ sufficiently large, then apply the sharp bound to the finitely many remaining offsets, for which $A_x=O_M(\log L)$ by the survival upper bound and the tail estimate below. Include $b_0$ once. Sending $\delta$ down to zero and then the parameter in the sharp bound up to one proves (1).

### The square constant

At fixed offsets $(a,b)$ from a corner, let $Q$ be the positive quadrant. A free coordinate has jump rate $1/2$. By reflection its half-line survival from $a$ is the sum of its free kernel from zero over $1-a,\ldots,a$. At fixed offsets each term is asymptotic to $1/\sqrt{\pi u}$ by rescaling the Fourier integral at zero (domination by a Gaussian). Thus quadrant survival is asymptotic to $4ab/(\pi u)$. Up to time $L^{2-\epsilon}$, $0<\epsilon<1$, replacing the quadrant by the square costs at most $C\exp(-cL^\epsilon)$ in survival, by the exponential martingale for the coordinate displacement with parameter proportional to $L^{-1+\epsilon}$. For an upper bound integrate quadrant survival up to $L^2$. The residual square lifetime contributes $O_{a,b}(1)$ by survival at $L^2$ and the maximal mean $O(L^2)$. Sending $\epsilon\downarrow0$ gives $h_x\sim (8ab/\pi)\log L$. The diagonal increases to the quadrant diagonal $g_Q(a,b)$.

For $(a,b)\ne(1,1)$, $g_Q(a,b)\le 2a\le ab$. Indeed send half a unit straight to the closer exterior line, and a quarter each along the two neighboring parallel paths, with an initial side step. Stop upon reaching the exterior. The sum of squared currents is at most $3a/8+1/8\le a/2$. Pair this flow with the Green gradient by telescoping and apply Cauchy-Schwarz with edge energy $4g_x$, first in the finite square. At $(1,1)$ the diagonal exceeds one because of immediate two-step returns. Thus the smallest coefficient comes strictly from the corners. Estimate (5) excludes minimizers with unbounded $b$.

For the exact value use
\[
 D(z)=\int_{[-\pi,\pi]^2}\frac{1-\cos(k\cdot z)}
 {1-(\cos k_1+\cos k_2)/2}\frac{dk}{(2\pi)^2}.
\]
Reflection in both axes gives $g_Q(1,1)=2D(2,0)-D(2,2)$ by integrating the four heat kernel images. Each free difference is integrable by this formula. Symmetry gives $D(1,0)=1$, and harmonicity at $(1,0)$ gives $D(2,0)=4-2D(1,1)$. Put $k_1=u+v,k_2=u-v$ modulo $2\pi$, a surjective torus homomorphism preserving normalized measure. Averaging $1/(1-\cos u\cos v)$ over $v$ gives $1/|\sin u|$ by the tangent half-angle substitution. Integrating $(1-\cos(2ju))/|\sin u|$ with normalized measure for $j=1,2$ gives $D(1,1)=4/\pi$, $D(2,2)=16/(3\pi)$. Hence $g_Q(1,1)=8-64/(3\pi)$ and (2) follows.

## 6. Three or more faces

At a corner in $d\ge3$ the probability of survival to time $u\ge1$ is at most $C u^{-3/2}$ by the three independent coordinate constraints in (5), with rates adjusted to $1/d$. Thus $A_x\le h_x\le C_d$. The chance $(1-A_x/N)^n$ that even the continued full paths miss this site stays bounded below. This applies for arbitrarily large fixed $t$.

In $d\ge4$ choose $\lfloor\sqrt L/4\rfloor$ targets with three coordinates equal to one and the fourth spaced by $\lfloor\sqrt L\rfloor$ in the middle half of its range. Hold any remaining coordinates fixed. Each has bounded $A_x$. For distinct targets $x,y$ the sum over starts of the probability of visiting both is at most $A_x J_y(x)+A_y J_x(y)=o(1)$ uniformly, by first hit and the strong Markov property. Indeed, to reach distance $r$ one must survive until time $\sqrt r$ or make at least $r$ jumps by then. Both probabilities vanish uniformly. The probability that all full paths avoid both is therefore $(1-(A_x+A_y-o(1))/N)^n$, within $o(1)$ of the product of the two avoidance probabilities. The fraction of such targets avoided has variance $o(1)$ and mean bounded below. This proves the last assertion.

## 7. The auxiliary rate in the question

Write $H$ for the maximum exit time of independent walks from all sites as in HJJM. In discrete steps, or with rate-one clocks, the worst mean is at most $C D_0^2$. Iteration and a union bound give $\Pr(H\ge m)\to0$ for $m=C' D_0^2\log N$ with $C'$ large. Thus $mF_V\to0$ on balls. On squares write $\gamma=3(t-\rho)/(3\pi-8)$. For $\gamma>2$ this choice works. For $\gamma<2$ no choice works, since even a center walk survives a small fixed multiple of $L^2$ with probability bounded below, by the squared-displacement maximal inequality. In particular there are always densities in $(\rho,1)$ failing the auxiliary estimate. This settles the universal rate question negatively on squares. At the single equality $\gamma=2$ we obtain $F_V=L^{-2+o(1)}$ and coverage still tends to one. We leave the finer logarithmic rate test at that density undecided. Failure of this sufficient estimate does not imply failure of mixing.

## References and scope

* [PC-10368](https://openrsi.foundation/openrsi-physics/commons/p/PC-010368/) and [Hoffman, Johnson, Junge and Meisel, Cutoff for activated random walk, Theorem 1.2 and Section 1.3](https://arxiv.org/abs/2501.17938).
* [Levine and Liang, Exact sampling and fast mixing, Section 2](https://arxiv.org/abs/2110.14008), [Rolla, Section 2](https://arxiv.org/abs/1906.05037), and [Johnson, Junge and Meisel, Theorem 1.1 and Proposition 3.2](https://arxiv.org/abs/2609.31843) for sampling, stacks and the finite-window replay method.
* Y. Shmalo, [The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335), [Density, aggregate shape and relaxation, Theorem 1 and Lemma 5](https://doi.org/10.5281/zenodo.25160414), [Total variation cutoff on balls, Lemma 3](https://doi.org/10.5281/zenodo.25163932), [Mixing on wired cubes, Section 7](https://doi.org/10.5281/zenodo.25159348) and [Mixing on cubes and conditional cutoff, Lemma 4 and Sections 5–6](https://doi.org/10.5281/zenodo.25498339).
* Earlier Commons work [PC-7381, Section 2 of the pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/ec4a8d1bd727d82f1042c112474999a1ce8a96b9/pc-7381-ball-window/proof.md) and [PC-12562, shrinking band](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md). The smoothing calculation is included to isolate the input used here.
