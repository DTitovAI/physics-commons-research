# A fixed extended source whose origin law oscillates

## 1. The answer depends on the interior convention

For the hypotheses in PC-12559 the universal assertion is false. Take dimension one, any fixed finite $\lambda>0$, and put $p=\lambda/(1+\lambda)$. We construct **one** bounded open symmetric source $A$ of boundary measure zero such that its largest open finite-volume quadrature representative is $(-2,2)$ and
\[
 \liminf_{\epsilon\downarrow0}\Pr(s_\epsilon(0)=1)=0,\qquad
 \limsup_{\epsilon\downarrow0}\Pr(s_\epsilon(0)=1)\ge p>0 .              \tag{1}
\]
Here $s_\epsilon$ is the terminal occupation bit after starting one active per site in $A$ on the infinite mesh. Both subsequences can use reciprocal integer meshes. The continuum mass on each half-line is exactly $2\rho$, also at every finite stage. Thus even $V=\{0\}$ fails. By Hoffman, Richey and Son, Theorem 1.1, the one-site point-source probability on the line tends to the positive critical density.

There is a qualification essential to the answer. In Levine and Silvestri, §3, Conjecture 6 specifies the open set only up to null sets and Conjecture 7 assumes $0\in A^*$. An open set containing a point in the topological sense need not have strictly positive limiting jump potential there. In this example the **entire** interval satisfies every required quadrature test and is the interior of the support of the limiting mass. Deleting the origin gives another valid open representative. If one specifically defines $A^*$ to be the strict positivity set of the obstacle potential, or requires the point to be interior for every admissible representative, the example does not meet that stronger hypothesis. We make no claim about convergence under those conditions. All uses of the word interior below refer to ordinary topological interior of the explicitly exhibited quadrature domain.

We first record the elementary geometric mechanism, then construct the source. A proof of the stochastic input, independent of the companion submission PC-7377, follows in Section 5.

## 2. Two sides of a touching configuration

Write $\rho\in(0,1)$ for the point-source density, equal to the wired interval density by Hoffman, Johnson and Junge (HJJ), Theorem 1.1 and Corollary 8.9. Work on the right half-line with a set $F$ close in symmetric-difference measure to
\[
 F_0=(1-\rho,1+\rho).
\]
Keep all sources in a fixed band $[l,h]$ with $0<l<1-\rho<1+\rho<h<2$. Reflect to get $A_F=F\cup(-F)$. Define
\[
 m=|F|,\qquad J=\int_F t\,dt,\qquad D=m^2/\rho-2J .
\]
At the reference set $m=J=2\rho$ and $D=0$. For $D\ge0$ use $a=0$, $b=m/\rho$. For $D<0$ use
\[
 a=J/m-m/(2\rho)=-D/(2m),\qquad b=J/m+m/(2\rho).
\]
In each case $a<l<h<b$ for sufficiently close $F$. On $[a,b]$ set
\[
 V(x)=\rho(b-x)^2-2\int_x^b(t-x){\bf1}_F(t)\,dt .                       \tag{2}
\]
Extend by zero elsewhere on the right and by reflection on the left. On $[a,l]$ the expression is $D+\rho x^2$ in the joined case and $\rho(x-a)^2$ in the separated case. On $[h,b]$ it is $\rho(b-x)^2$. It glues with continuous first derivative, including at zero. At the reference configuration it is strictly positive on $[l,h]$, because on the filled interval it is concave with positive endpoint values and outside it the displayed quadratics apply. On this compact band the integral and the endpoint expression vary uniformly continuously with the symmetric-difference measure. Thus the same strict positivity holds throughout a fixed neighborhood of $F_0$. In particular
\[
 V''=2(\rho{\bf1}_{\{V>0\}}-{\bf1}_{A_F}),\quad V\ge0
\]
in distributions. For $D<0$ there is a genuine empty interval $(-a,a)$. For $D>0$ the central value is strictly positive. At $D=0$ the two regions touch. The calculation also holds for the limiting countable union below.

We will use the following two consequences for **fixed finite unions of open intervals** in this neighborhood, with mesh $1/n$.
* If $D<0$, the probability of a visit to 0 tends to zero.
* If $D>0$, the probability of a visit to 0 tends to one.

Only these fixed-source assertions are needed. No uniform control as $D$ approaches zero is assumed.

## 3. Changing the moment at fixed mass while freezing meshes

Set $s=(1+\rho)/2$, so $\rho<s<1$. Choose an open interval $U$ about 1 whose closure lies in $F_0$ and whose translates by $\pm s$ have closures strictly in $(0,2)$ outside the closure of $F_0$, one on each side. Take the fixed band of Section 2 wide enough to contain all three intervals in its interior. Removing a finite union of closed subintervals of total length $r$ from the untouched part of $U$ and adding their translated interiors in an unused region at displacement $t=\pm s$ preserves $m=2\rho$. It changes $J$ by exactly $tr$ and $D$ by $-2tr$. In particular $b=2$ whenever $D\ge0$.

Choose disjoint reserve intervals $I_j$ in $U$, $j\ge1$, of lengths $c\,2^{-j}$ with gaps of the same lengths and just one irrational accumulation point in $U$. Also reserve a separate starting interval there. Take $c$ small enough that all changes remain in the neighborhood of Section 2. Choose $\tau>0$ sufficiently small that $3\tau/(4s)<c/2$ and the initial move below fits in the starting interval. Starting from $F_0$, move a closed subinterval of length $\tau/(4s)$ by $+s$ as just described. This gives $F_1$ with $D=-\tau/2$. Every $F_j$ will be a finite union of open intervals with
\[
                  m=2\rho,\qquad D(F_j)=(-1)^j\tau 2^{-j}.              \tag{3}
\]

Given $F_j$, choose an integer $n_j>n_{j-1}$ (start with $n_0=0$) so large that on mesh $1/n_j$ the visit probability is at most $2^{-j}$ for odd $j$, and at least $1-2^{-j}$ for even $j$. Section 5 proves existence. Use displacement $t_j=(-1)^js$ and total length $r_j=3\tau 2^{-j}/(4s)$. In $I_j$ forbid both the earlier grids $n_i^{-1}\mathbb Z$ and their translates $n_i^{-1}\mathbb Z-t_j$, for all $i\le j$. Only finitely many points are forbidden within $I_j$. The complement contains finitely many disjoint nondegenerate closed subintervals of total length exactly $r_j$, since $r_j<|I_j|/2$. One may shrink its component intervals from both ends in the same proportion until their total length is $r_j$.

Move those pieces as above. No reserve or target overlaps any earlier change, and
\[
 D(F_{j+1})-D(F_j)=-2t_j r_j=(-1)^{j+1}3\tau 2^{-j}/2 .
\]
This gives (3) and leaves all previous grids unchanged, including membership at endpoints. Reflect the changes to the negative half-line.

Define $F$ by all the moves, also deleting the irrational accumulation point of the removals. The union of removed closed pieces together with this point is closed. The added intervals are open. Thus $F$ is open and its boundary is contained in a countable set of endpoints and at most three accumulation points. We have $|F\triangle F_j|\to0$, so $m=J=2\rho$ and $D(F)=0$. The one additional deletion affects none of the rational grids. The accumulation points of the additions are outside the original source and are not added. Reflection preserves the frozen grids. Put $A=A_F$ from now on. On each chosen mesh the **entire initial lattice configuration** agrees with the one chosen at that stage.

For any finite input on the line, conditional on the data with all sleep bits at zero suppressed, visiting zero is determined before its first local instruction is needed. If the suppressed jump count at zero is $k>0$, vacancy on a visit requires the $k$-th sleep bit there to vanish, as proved in Section 5. Consequently
\[
 p\Pr(\text{visit }0)\le\Pr(s(0)=1)\le\Pr(\text{visit }0).
\]
One can first apply this in a killed interval and pass to the whole line by confinement. Contrasting the odd and even grids proves (1). This is a deterministic existence construction. The choices of grids depend on probabilities, never on realized walks.

## 4. Checking the quadrature hypothesis at zero

For the limiting set $D=0$ and $b=2$. Take the joined open interval $\Omega=(-b,b)$. It contains the entire source. On the right half $(0,b)$, $V$ and $V'$ vanish at both ends. Thus the measures ${\bf1}_F dx$ and $\rho\,dx$ on that half have identical mass and first moment by (2). For $0<t<b$ their difference integrates $-|x-t|$ to $V(t)\ge0$ by two integrations by parts. The same holds on the reflected half. Piecewise affine concave tests are affine plus nonnegative combinations of such kernels. An integrable concave test is a decreasing limit of finite minima of upper supporting lines at a dense set, with integrable difference from the first line. This proves the inequality for all integrable concave tests on each half. In one dimension integrable superharmonic tests have concave representatives on intervals by the distributional mean inequality. Restricting a concave test on $\Omega$ to the halves and adding proves precisely the required inequality on the **joined** interval. It proves the statement on the punctured interval as well.

For completeness every finite-volume open competitor $\Omega'$ agrees almost everywhere. Applying both signs of affine functions on each component separately gives equal mass and first moment there with the restricted source. In particular all components meet the bounded source and have uniformly bounded length. Write $W(t)=\int|x-t|(\rho{\bf1}_{\Omega'}-{\bf1}_A)(x)\,dx$. The moment conditions give zero off $\Omega'$, and the kernel test on the component containing $t$ gives $W\ge0$ there. Thus $W''=2(\rho{\bf1}_{\Omega'}-{\bf1}_A)$, and
\[
 -\int |(V-W)'|^2
 =2\rho\int (V-W)({\bf1}_\Omega-{\bf1}_{\Omega'})\ge0.
\]
The sign follows from vanishing outside each respective open set. Hence $V=W$ and the indicators agree almost everywhere. No open competitor can include a point outside $(-b,b)$ without excess positive measure. The joined interval is therefore the largest admissible open set. The null-set ambiguity has not been used to insert an isolated open point.

## 5. Why the two fixed-source visit tests hold

We give the line argument here so the counterexample can be checked without a second new result. It uses the wired estimates of HJJ, elementary currents and a compactness argument. Block replay and saturation are related to Shmalo, Proposition 8 and Lemma 9. The companion PC-7377 proof obtains a finite discrepancy comparison by a different last step.

**Localization and a vacancy estimate.** Start with any deterministic all-active input $b_i$ in $[-Kn,Kn]$ of total mass at most $Kn$, using a sufficiently large fixed $K$. First kill on reaching $\pm M$, $M=\lceil Cn\rceil$ with $C$ a sufficiently large constant. Use the abelian stack construction (Rolla). At each site record independent fair arrows for jumps and independent bits of parameter $p$ for whether there is at least one sleep attempt in each gap before the next arrow. These are the iid instruction stacks grouped by jumps. For $j>0$ total inputs including initial particles the number of locally emitted jumps is $j-\xi_i(j)$ with $\xi_i(j)$ the bit before arrow $j$. Earlier sleeps are ineffective in company or reversed by later arrivals. For zero inputs the output is zero. The response is nondecreasing. Updating it by arrivals starting from zero jump counts yields the least solution, since each round is a legal batch processing of the deliveries and monotonicity bounds the rounds by every fixed point.

Suppress sleeps on a fixed set $D$ by setting all its bits to zero. Jump counts can only increase. If all sites in $D$ were visited and end empty, the original counts also solve the suppressed equations, so by leastness they coincide with the suppressed counts. The positive suppressed counts specify one necessary zero bit per site, independently of all bits in $D$. Thus the joint event costs at most $(1-p)^{|D|}$. For $D=\{0\}$ the first visit is also unchanged under suppression, which gives the conditional estimate used in Section 3. This argument is a specialization of the necessary last-bit test in PC-11499.

Choose $\theta>0$ small enough that the binary entropy $h(\theta)$ in nats satisfies $h(\theta)+(1-\theta)\log(1-p)<0$, with $\theta<1/2$. A specified string of $r$ sites is fully visited but retains fewer than $\theta r$ sleepers with probability at most $e^{-cr}$ by summing the preceding estimate over vacant subsets of size at least $(1-\theta)r$. Exiting requires full visitation of an exterior string longer than $Kn/\theta$ on one side when $C$ is large. Mass conservation excludes its retaining so many sleepers. This gives confinement with exponentially high probability and allows the same coupling with the whole-line stabilization. For fixed finite input one can let the box tend to infinity to get almost sure termination. Finite killed stabilization, including suppression, is almost sure since each label's jumps are bounded in law by a walk lifetime to the sink.

**Uniform macroscopic regularity.** Denote the jump counts by $u_i$, terminal bits by $s_i$, net current from $i$ to $i+1$ by $f_i$, and right minus left jumps from $i$ by $d_i$. On confinement,
\[
 f_i-f_{i-1}=b_i-s_i,\qquad u_{i+1}-u_i=-2f_i+d_i+d_{i+1}.
\]
Set $D_{-M}=0$ and $D_{i+1}-D_i=d_i+d_{i+1}$, taking zero jumps at the sinks. Total jumps are at most $T=C_1n^3$ rounded up with probability tending to one. Indeed attach independent walks to the labels and reveal their steps on demand. Each killed lifetime has mean at most $M^2$ by the quadratic martingale and a uniform exponential moment after division by $M^2$, by Markov's inequality in successive blocks of $2M^2$. The sum over at most $Kn$ labels has the claimed bound for large $C_1$. In a nonanticipating schedule, each $D_i$ is a sum over jumps of predictable coefficients of magnitude at most two times fresh signs. Stop at $T$ and pad by zeros. The probability of exceeding $n^{7/4}$ in absolute value at any endpoint on the cap is at most $2(2M+1)\exp(-n^{7/2}/(8T))$. Thus $D/n^2$ is uniformly negligible in probability. The linear interpolation of $(u-D)/n^2$ on the spatial scale $1/n$ is uniformly bounded and Lipschitz there since $|f_i|\le Kn$.

**Testing for saturation.** For a fixed rational $\eta>0$ small, take intervals of $r=\lfloor\eta n\rfloor$ consecutive sites. For each interval use the input on it plus the two incoming counts from outside, placed in advance at its ends. The internal topplings can be replayed legally in order with arrivals advanced. Legality is preserved by extra particles and additions commute locally with legal operations, so the final bits are exactly those of the killed interval with this input. For each block union over the at most $(T+1)^2$ choices of incoming counts on the cap. This avoids conditioning on the counts.

For a fixed such input and $0<\delta<\min(\rho,1-\rho)$ the probability of exceeding $(\rho+\delta)r$ sleepers is exponentially small in $r$ by HJJ Theorem 8.4. If at least $4r^2$ input particles are available at the left end, reserve one there and send extras through occupied sites until reaching an unoccupied site or exiting. All moves are legal in company. While a vacancy remains, the chance to fill the first one before exiting on the left is at least $1/r$ by gambler's ruin. At least $3r^2$ trials are available, so failure to fill all sites is exponentially unlikely by binomial comparison. With full coverage route all excess out in company. The unused instructions are fresh and one active remains everywhere. HJJ Proposition 8.5 and the one-per-site sampler of Levine and Liang now give at least $(\rho-\delta)r$ sleepers except with exponentially small failure. The first $16r^2$ arrows at each site point right at least $4r^2$ times except with probability $O(n)e^{-c r^2}$ over all sites. Consequently every block passes the upper test, and every block immediately preceded by a site with at least $16r^2$ jumps passes the lower test, with probability tending to one. All union factors for the interval tests are polynomial.

**Identification.** Fix one of the finite-stage sets $A_F$. The input measures with mass $b_i/n$ at $i/n$ converge to ${\bf1}_{A_F}dx$. Take limits of good realizations, imposing the preceding tests on successively longer finite lists of rational $\eta,\delta$ tending to zero. One can do this on events of probability tending to one by increasing the list length sufficiently slowly. Compactness gives a subsequential uniform limit $U$ of the interpolated $u/n^2$ and a weak limit $g\,dx$ of the terminal bits with mass $1/n$ per occupied site. The density exists and is at most one by the lattice bound. The current equations, summed against smooth tests by discrete summation by parts, give
\[
 U''=2(g-{\bf1}_{A_F}),\qquad U\ge0,\qquad U(-C)=U(C)=0.
\]
Indeed the second difference of $u-D$ is $2(s-b)$ and the correction vanishes uniformly after rescaling. Tiling any fixed interior interval by length-$r$ blocks and then sending $\eta,\delta$ to zero gives $g\le\rho$ almost everywhere. On each compact interval in $\{U>0\}$ the preceding neighbor of each block has more than $16r^2$ jumps for sufficiently small $\eta$ and large $n$, by uniform convergence on a slightly enlarged interval. The same tiling gives $g=\rho$ there almost everywhere. A countable exhaustion suffices.

The explicit $V$ in (2) satisfies all these conditions, taking $C$ larger than its support. Integration by parts gives
\[
 -\int |(U-V)'|^2=2\int(U-V)(g-\rho{\bf1}_{\{V>0\}})\ge0.
\]
Where $U>V$ the first density is saturated, where $U<V$ the second is saturated. Thus $U=V$ and $g=\rho{\bf1}_{\{V>0\}}$. All good subsequential limits coincide, proving convergence in probability. If $V(0)>0$, even the jump count at zero is positive with probability tending to one. For a strict gap, choose a fixed closed subinterval of positive length on **each** side of zero strictly within the source-free gap. A visit to zero requires crossing one such entire string. Its sleeper mass divided by $n$ tends to zero, while full visitation with so little retention is exponentially unlikely by the string estimate. This proves both tests.

## References and scope

* [PC-12559](https://openrsi.foundation/openrsi-physics/commons/p/PC-012559/), [Levine and Silvestri, §3, Conjectures 6 and 7](https://arxiv.org/abs/2306.01698). The obstruction is the contact point in the largest open representative.
* [Hoffman, Johnson and Junge, Theorem 1.1, Theorem 8.4, Proposition 8.5, Corollary 8.9](https://arxiv.org/abs/2406.01731), [Hoffman, Richey and Son, Theorem 1.1](https://arxiv.org/abs/2601.07816).
* [Rolla, abelian stacks](https://arxiv.org/abs/1906.05037), [Levine and Liang, Theorem 1](https://arxiv.org/abs/2110.14008).
* [Shmalo, Density, aggregate shape and relaxation for activated random walk, Proposition 8 and Lemma 9](https://doi.org/10.5281/zenodo.25160414). The proof here uses interval estimates from HJJ directly. [Earlier vacancy work PC-11499](https://github.com/OpenRSI-Foundation/physics-commons/issues/7544). The finite comparison in PC-7377 and the lemma here share techniques. The frozen-source counterexample is the distinct claim in this submission.
