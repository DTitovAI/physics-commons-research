# The four-mode resonant cascade admits a unique steady state at all positive bath temperatures

Denis Titov · Independent researcher · [PC-2818](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2818)

## Statement

Use the Hamiltonian, doubled relative phases and independent endpoint baths of PC-2818. Let $n=4$, $T_1,T_4>0$, $\gamma=4/5$ and take any of the allowed functions $g$. Let $S=\sum I_j$. Then:

1. For every $\lambda>0$ there is a finite constant $C_\lambda$ such that for every positive initial state $a$ and every $t\ge0$,
$$
 \mathbb E_a e^{\lambda S(t)}
 \le C_\lambda\left(1+e^{-\eta t} e^{\lambda S(0)}\right),
 \qquad \eta=\frac{\lambda\gamma(T_1+T_4)}{100}.                     \tag{1}
$$
2. There is exactly one invariant probability on the strictly positive-action sector. It has every exponential moment of $S$. The transition laws from every point of this sector converge to it in total variation.

The new argument proves (1) without invoking any invariant probability for the physical process. Part 2 specializes the finite-mean boundary and uniqueness arguments of [the preceding submission, issue 870](https://github.com/OpenRSI-Foundation/physics-commons/issues/870). The [positive-sector appendix](positive.md) gives a self-contained proof of these steps at length four. This answers the first length in the question. For every $n\ge5$ the same uniform estimate (1) is impossible. A [logarithmic persistence bound](longer.md) shows why the initial distribution of action matters. The stationary-law question at those lengths remains open here. No upper bound on the mixing time is asserted.

The [three-mode result of Hani, Li, Nahmod and Staffilani, Theorem 1 and Section 4](https://arxiv.org/pdf/2505.16018) motivates separating large actions from extinction. At length four the extra interior bond contributes at the same scale as the large terminal angular drift. The argument here retains its motion. The main device combines a limiting occupation law, an exact symmetry of the two interior modes, and two strict pointwise inequalities on a three-dimensional compact set.

## 1. Loss and a hypothetical escape law

Write $M=1+S$, $B_i=I_i$ for $i=1,4$, $A_1=I_2$, $A_4=I_3$ and
$$
 D=B_1^3+B_4^3+2B_1 A_1+2B_4 A_4,\qquad
 T_*=T_1+T_4,\qquad J=T_1 B_1+T_4 B_4 .
$$
Use the [coordinates and lifetime proof in Section 1 of the previous work](https://github.com/DTitovAI/physics-commons-research/blob/94ba56565270bd6357bc99e39d8f72088d1eca9a/pc-2818-boundary-invasion/proof.md). In particular the solutions are conservative, as also shown in [Appendix A](positive.md). Removing the common doubled angular velocity $2S$ gives drifts
$$
 dI_j/dt=2I_j\sum_{k\sim j} I_k\sin(\alpha_j-\alpha_k),\qquad
 d\alpha_j/dt=-I_j+2\sum_{k\sim j}I_k\cos(\alpha_j-\alpha_k)
$$
before adding the two thermostats. Each bath adds $\gamma(T_i-B_i^3-2B_i A_i)$ to the action drift, $\sqrt{\gamma T_i B_i/2}$ to its noise amplitude, and a separate angular noise of amplitude $\sqrt\gamma\,g(A_i)$. Write $L$ for the generator and $\Gamma$ for the instantaneous quadratic covariation, without a factor of one half. Pair cancellation gives
$$
 LM=\gamma(T_*-D),\quad \Gamma(M,M)=\gamma J/2,\quad
 Lw=\lambda\gamma w(T_*-D+\lambda J/4),\qquad w=e^{\lambda M}.       \tag{2}
$$
For every fixed $\lambda>0$, $Lw\le C_\lambda w$ because of the cubic losses. Localization at large $M$ and Fatou give a finite bound on $\sup_{s\le t}\mathbb E w(s)$ on each finite interval. Using the same argument at any larger exponential rate gives integrability of $w$ times every fixed power of $M$ on finite intervals. Thus Itô's formula can be integrated in expectation for all the tests below. Their martingale terms are square integrable on each such interval. No bound uniform in the terminal time has entered yet.

Fix $\lambda>0$ and write $\eta=\lambda\gamma T_*/100$. Set
$$
 Z=\int_0^t e^{\eta(s-t)}\mathbb E w(s)\,ds,\qquad
 [H]=Z^{-1}\int_0^t e^{\eta(s-t)}\mathbb E[w(s)H(s)]\,ds .
$$
For $t>0$, the discounted expectation identity from (2) is
$$
 \frac{\mathbb E w(t)-e^{-\eta t}w(0)}{Z}
 =\lambda\gamma\big((101/100)T_*-[D]+\lambda[J]/4\big).
$$
The right side is bounded above uniformly in the initial condition and time, using $\lambda J/4\le D/2+C_\lambda$. Thus it suffices to bound $Z/(1+e^{-\eta t}w(0))$ uniformly.

Suppose this ratio tends to infinity along a sequence of initial states and times. Then $Z\to\infty$ and $M\to\infty$ in the weighted probability measures, since the weight from $M\le K$ is at most $e^{\lambda K}/(\eta Z)$. We obtain
$$
 [D]\le (101/100)T_*+\lambda[J]/4+o(1).                       \tag{3}
$$
The same pointwise inequality gives boundedness of $[D]$, and $\mathbb E w(t)/Z$ is bounded as well. We shall prove $[J]\to0$.

View either end as the left end, with bath index $i$, adjacent interior action $A_i$ and opposite interior action $A_{i'}$. Use
$$
 x=A_i/M,\quad z=A_{i'}/M,\quad
 \phi=\alpha_{\rm near}-\alpha_{\rm far},\qquad
 \theta=\alpha_i-\alpha_{\rm near},\qquad Y=M B_i.
$$
Retain both orientations simultaneously. Swapping ends interchanges $x,z$ and negates $\phi$. Extract a common subsequential limit $\mu$ of the weighted probabilities in the compact variables consisting of both fractions, the three angles, and both $Y$'s in $[0,\infty]$. Then $x+z=1$ almost surely, since $[B_i^3]$ is bounded and $M\to\infty$ in probability. Also
$$
 \int (x Y_1+z Y_4)\,d\mu\le\liminf [B_1 A_1+B_4 A_4]<\infty             \tag{4}
$$
in the left orientation, using $0\cdot\infty=0$. Indeed, truncate both $Y$'s by a common constant and then let it increase. In particular $Y$ is finite almost surely where its corresponding $x>0$.

## 2. Fast generator identities

Define
$$
 \begin{split}
 \mathcal D&=2x(1-x)\sin\phi\,\partial_x
           +(1-2x)(1+2\cos\phi)\,\partial_\phi,\\
 \mathcal A&=\mathcal D+
   [x-2(1-x)\cos\phi+2x\cos\theta]\partial_\theta+
    \tfrac{\gamma x}{2}\partial_{\theta\theta},\\
 \mathcal B&=\mathcal A+
 [2xY(\sin\theta-\gamma)+\gamma T_i]\partial_Y+
 \tfrac{\gamma T_i}{4}Y\partial_{YY}.
 \end{split}                                                     \tag{5}
$$
For each orientation the limit satisfies
$$
 \int\mathcal A f\,d\mu=0,\qquad \int\mathcal B f\,d\mu=0             \tag{6}
$$
for smooth tests in $(x,\phi,\theta)$ in the first identity, and smooth tests also depending on $Y$ with bounded support in $Y$ in the second. Tests may be nonzero at $Y=0$. The second integrand is zero at $Y=\infty$.

Here are the details of the limiting argument. In the physical variables apply Itô to $e^{\eta(s-t)}w f/M$ and divide its expectation identity by $Z$. The terminal term tends to zero by splitting at $M=K$, using $\mathbb E w(t)/Z=O(1)$ above the cutoff and then taking $K$ to infinity. The initial term is bounded by $\|f\|_\infty e^{-\eta t}w(0)/Z$ and vanishes. Terms involving $(L+\eta)(w/M)/w$ are bounded by $C(1+D)/M$ in absolute value. Their weighted expectation vanishes, since $D$ is bounded on each fixed $M$ sublevel and $[D]$ is bounded. We list the other coefficients to justify the limit even without uniform integrability of $D$.

Let $\theta'$ denote the analogous angle at the other bath. In $L/M$ the drift of $x$ is
$$
 2xz\sin\phi-2x B_i\sin\theta/M
 -x LM/M^2+x\Gamma(M,M)/M^3 .
$$
That of $\phi$ is $(z-x)(1+2\cos\phi)+2(B_i\cos\theta-B_{i'}\cos\theta')/M$. The drift of $\theta$ is $x-2z\cos\phi+2x\cos\theta-B_i(1+2\cos\theta)/M$. Its variance coefficient is $\gamma g(A_i)^2/M=\gamma x+O(1/M)$, since $g(a)^2-a$ is bounded. The angles have zero quadratic covariation with the actions. For $Y$ the drift in $L/M$ is
$$
 2xY(\sin\theta-\gamma)+\gamma T_i-\gamma B_i^3+
 Y LM/M^2+\Gamma(M,B_i)/M .
$$
Here $\Gamma(M,B_i)=\gamma T_iB_i/2$ and $B_i=Y/M$ on bounded $Y$. For its variance the exact expression is
$$
 \Gamma(Y,Y)/M=\gamma T_iY/2
       +2B_i\Gamma(M,B_i)+B_i^2\Gamma(M,M)/M .
$$
These errors tend to zero in weighted mean when multiplied by the indicated derivatives. In particular $\Gamma(x,x)/M=x^2\Gamma(M,M)/M^3$ tends to zero and the $x,Y$ cross term vanishes by Cauchy–Schwarz. For the product with the weight, $\Gamma(M,x)=-x\Gamma(M,M)/M$ and $\Gamma(M,Y)=M\Gamma(M,B_i)+B_i\Gamma(M,M)$, the latter bounded on bounded $Y$. Multiplication by $(w/M)'/w$ gives a vanishing contribution. This proves (6) by weak convergence. We have not assumed that a limiting process is ergodic or even constructed such a process.

## 3. Which interior orbits can carry the escape law?

First consider $x=1$. To restrict the second identity in (6) to this face, multiply a test by a smooth cutoff equal to one there and supported on $1-x\le r$, with derivative bounded by $C/r$. Its additional drift is bounded and supported on a shrinking collar excluding the face, by the factor $x(1-x)$ in $\mathcal D$. Let $r\downarrow0$. On the face put
$$
 e(\theta)=1+\tfrac25\cos\theta+\tfrac45\sin\theta.
$$
At $\gamma=4/5$ direct differentiation gives $\mathcal B(Ye)=\gamma T_i e$ there. The coefficients of $Y$, $Y\cos\theta$ and $Y\sin\theta$ are all zero. This test is legitimate by multiplying by a smooth cutoff of $Y/R$ equal to one for $Y\le R$ and zero for $Y\ge2R$, then using (4) and domination by $C(1+Y)$ on the face. Since $e\ge1-2/\sqrt5>0$ and $T_i>0$, the face has zero mass. Reflection eliminates $x=0$. Thus $Y_1,Y_4$ are finite almost surely and both $B_i=Y_i/M$ tend to zero in weighted probability. Their bounded third moments imply $[J]\to0$. Hence
$$
 \limsup[D]\le (101/100)T_* .                                           \tag{7}
$$

By (6) the marginal of $(x,\phi)$ is invariant for the smooth complete flow of $\mathcal D$ on the compact cylinder. Indeed test on a smooth function composed with that flow for any fixed time and differentiate its integral. The first integral is
$$
 h=x(1-x)(1+2\cos\phi).
$$
On $h=0$ in the interior one has $\phi=\pm2\pi/3$ and $x$ strictly monotone. There is no invariant probability supported there, by recurrence or by integrating the strict drift on each of these two invariant arcs. Thus $h\ne0$ almost surely.

Every other orbit is periodic or a fixed point, and its time average of **every odd polynomial in $2x-1$ is zero**. In fact on $h\ne0$,
$$
 \dot x^2=(3x(1-x)-h)(x(1-x)+h).
$$
For $0<h<3/4$ the two turning points satisfy $x(1-x)=h/3$, and for $-1/4<h<0$ they satisfy $x(1-x)=-h$. Each is simple, and the angular drift there is nonzero. The travel time is finite. Each branch traverses a symmetric interval with the same speed at $x$ and $1-x$. At the two extremal levels $x=1/2$. Bounded convergence applied to time averages proves the asserted cancellation in $\mu$, without a density assumption on its distribution of $h$.

## 4. The strict lower bound and contradiction

The [certificate](certificate.md) gives two smooth functions $F,G$ of $(x,\phi,\theta)$ and an odd polynomial $O$ such that throughout the cylinder times the circle,
$$
 \begin{split}
 \mathcal A F+2x(\sin\theta-\gamma)F+2\gamma x &\ge x/100,\\
 F+\mathcal A G+O(2x-1)&\ge 1+1/100.
 \end{split}                                                    \tag{8}
$$
Here $O$ denotes an actual polynomial, not an order estimate. The inequalities hold separately for either terminal orientation, with identical coefficients. No pointwise sign on $F$ is required.

Use $\mathcal B(YF)$ in (6). To justify the test, first multiply by a smooth cutoff in $h$ vanishing near zero. Since $\mathcal D h=0$, the generator does not differentiate this multiplier. On its support $x$ is bounded away from zero, so (4) permits removal of the $Y$ cutoff used in Section 3. By (8), for any such nonnegative cutoff $\chi$,
$$
 (2\gamma-1/100)\int \chi(h) xY\,d\mu
       \ge \gamma T_i\int\chi(h) F\,d\mu .
$$
Take $\chi$ bounded by one and tending to one off zero. We can pass to the limit by (4) and boundedness of $F$. Now use the second inequality in (8), the first identity of (6) and the cancellation in Section 3. This gives
$$
 2\int xY\,d\mu\ge \frac{2\gamma}{2\gamma-1/100}\frac{101}{100}\,T_i
 =\frac{808}{795}\,T_i .                                      \tag{9}
$$
Adding (9) for the two orientations, (4) forces $\liminf[D]\ge(808/795)T_*$, in contradiction with (7), since $808/795>101/100$. This proves the claimed uniform bound on the ratio involving $Z$. The discounted identity then gives (1) after absorbing the constant factor $e^\lambda$ in $w$. The factor in (9) is a contradiction for a hypothetical escape law, not a claim on the dissipation rate under the physical stationary law.

## 5. Existence and ergodicity

Equation (1) implies uniform integrability of $S$ for the expected occupation measures. This is exactly condition (1) of [issue 870, proof](https://github.com/DTitovAI/physics-commons-research/blob/94ba56565270bd6357bc99e39d8f72088d1eca9a/pc-2818-boundary-invasion/proof.md). Sections 1 and 4 there give tightness and invariance and use Section 3 there to exclude zero interior actions. In brief, retaining the phase of a missing site makes its average transverse logarithmic growth strictly positive at the first missing site of a stationary boundary stratum. The mean growth at the first index with any limiting boundary mass would then be positive, whereas integrating the log-action equation from a positive start gives a nonpositive limit. This eliminates all interior zeros. The [endpoint randomization proof](https://github.com/DTitovAI/physics-commons-research/blob/94ba56565270bd6357bc99e39d8f72088d1eca9a/pc-2818-boundary-invasion/control.md) gives equivalence of the positive-time transitions and hence uniqueness and total variation attraction as in Section 2 there. For the direct four-mode proof see [the positive-sector appendix](positive.md). There each interior site is adjacent to an autonomous bath when missing. In the positive sector both interior velocities can be prescribed simultaneously, and the two bath paths then recovered separately. No evaluation outcome for the earlier submission is assumed.

Finally each fixed exponential moment passes to the invariant law by lower semicontinuity along the occupation subsequence. Equivalently for every $\lambda>0$ its tail at level $R$ is bounded by $C_\lambda e^{-\lambda R}$. The constants need not be uniform in $\lambda$, the temperatures or $g$.
