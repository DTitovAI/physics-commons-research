# A positive-area horseshoe with stretched-exponential metric emergence

## Result

There is a $C^1$ diffeomorphism of the plane with a positive-area, locally maximal uniformly hyperbolic set $H$, conjugate to the full two-sided four-shift. For all sufficiently small $\varepsilon>0$, the metric emergence in PC-8375 satisfies

$$
 N(\varepsilon)\ \ge\ \exp(c\,\varepsilon^{-1/12})
$$

for some $c>0$. The sampling measure is ordinary normalized area on $H$ and the cost is Euclidean $W_1$.

The question appears in [P. Berger, *Emergence in dynamical systems*](https://arxiv.org/abs/2609.28264), Problem 3.5, with Definition 1.1. The geometric starting point is [R. Bowen, *A horseshoe with positive measure*](https://doi.org/10.1007/BF01389849), Invent. Math. 29 (1975), 203–204. We construct the distribution of future symbols first. A continuous conditional probability for adding one symbol at the front enables the differentiable construction. At the same time, arbitrarily many independent signs are detectable in long-run averages, at a polynomial cost in spatial resolution.

## 1. Markers, signs and votes

At each integer time $t$ the symbol is $(m_t,s_t)\in\{0,1\}\times\{-1,1\}$. The marker bits $m_t$ will be independent and fair. A type is a pair $(k,j)$ with $k\ge1$ and $j\ge0$. Write

$$
 a=2^j(2k-1),\quad d=\lfloor\log_2 a\rfloor,\quad
 L_{k,j}=2d+1,\qquad p_{k,j}=2^{-L_{k,j}}.
$$

Its code is $d$ zeros followed by the binary expansion of $a$. These words are prefix-free. The type at $t$ is read from the marker sequence starting at $t+1$. An infinite zero tail has no type. Write $I_t(k,j)$ for its type indicator, of expectation $p_{k,j}$.

For each type define a sign $T_t(k,j)$ by voting in the future. Put

$$
 e_{k,j}=2^{-k-5-4j},\qquad p=p_{k,j+1},\qquad
 N=\left\lceil \frac{256}{p^4 e_{k,j}}\right\rceil.
$$

The $N$ slots start at $t+L_{k,j}+1$ and are spaced by $L_{k,j+1}+1$. Vote by the sign of
$\sum_r I_r(k,j+1)s_r$ over these slots $r$, assigning $+1$ to a tie. Every such vote uses a fixed finite window, possibly very long.

For a future string $x$ beginning at $t+1$, define $\beta(x)=p_{k,j}T_t(k,j)$ at a site of type $(k,j)$, and zero at an untyped site. Define the reverse probabilities of prefixing a symbol by

$$
 q_{(m,s)}(x)=\frac{1+s\beta(x)}4.
$$

They sum to one, lie in $[1/8,3/8]$, and are continuous. Indeed they are locally constant at each typed future, and the amplitudes tend uniformly to zero with the initial run of zeros in the marker sequence.

## 2. A stationary law with a large family of distinguishable averages

Introduce independent fair signs $\theta_k$ which stay fixed under the shift, independent of both the markers and independent uniform seeds $U_t\in[0,1]$. For a truncation depth $J$, proceed as follows.

* At types with $j\ge J$, generate $s_t$ with conditional mean $p_{k,j}\theta_k$.
* In descending order of depth $j=J-1,\ldots,0$, generate $s_t$ at type $(k,j)$ with mean $p_{k,j}T_t(k,j)$.
* Use the seed $U_t$ for the sign at $t$, with probability of $+1$ equal to one half of one plus the specified mean. Untyped sites can use mean zero.

This is a measurable shift-equivariant operation on the inputs. The type of a site uses strictly later markers, and the signs in each vote come only from sites of strictly larger depth in the same channel $k$. At any site, the future symbols depend only on $\theta$ and the markers and seeds strictly later than that site. In particular the current marker and seed are fresh given the future and $\theta$.

### Error estimate without independent trees

Call the predictor at an active site incorrect when the sign used in its mean differs from $\theta_k$. The terminal predictor is always correct. For every $j<J$,

$$
 \Pr(T_t(k,j)\ne\theta_k\mid I_t(k,j)=1)\ \le\ e_{k,j}.
 \tag{1}
$$

Indeed, condition on this parent marker. The number $A$ of active child slots is binomial $(N,p)$ by disjointness of their marker windows, all beyond the parent code. Thus
$\Pr(A<3Np/4)\le16/(Np^2)$. By backward induction the expected number $B$ of active slots with incorrect predictor is at most $Np e_{k,j+1}$. Conditioning on the parent leaves this estimate unchanged since each slot's type and predictor use only later inputs and the independent signs $\theta$. Markov's inequality gives $\Pr(B>Np/4)\le4e_{k,j+1}$.

Now condition on all markers and $\theta$, and on all seeds except those at the active child slots. The child predictors are fixed: none of their descendants uses a seed at this child depth. The active spins are therefore conditionally independent. On $A\ge3Np/4$, $B\le Np/4$ the signed vote sum multiplied by $\theta_k$ has conditional mean at least $Np^2/4$ and variance at most $N$. Its chance of being nonpositive is at most $16/(Np^4)$. The sum of the three failure bounds is at most $e_{k,j}$ by the choice of $N$ and $e_{k,j+1}=e_{k,j}/16$. This argument permits arbitrarily overlapping descendant trees.

Take a weak subsequential limit of the joint laws of $\theta$ and the two-sided symbols as $J\to\infty$, on the compact product space. The law remains stationary and the independent fair laws of the $\theta$ coordinates and of the markers are preserved. Equation (1) passes to the limit for each fixed type by finite windows. Given the future symbols and $\theta$, the current symbol has conditional probabilities $q$. To see this, the truncated conditional probabilities differ from $q$ by at most $\tfrac12\sup_{k,j\ge J}p_{k,j}$, tending to zero. Test against continuous cylinder functions of $\theta$ and the future, use continuity and then the monotone class theorem. With $\theta$ integrated out the same probabilities apply.

Let $\nu$ denote the one-sided symbol marginal from time zero on. For a symbol $b$ and finite word $w$ we have

$$
 \nu[bw]=\int_{[w]} q_b(x)\,d\nu(x),\qquad
 8^{-|w|}\le\nu[w]\le(3/8)^{|w|}.
 \tag{2}
$$

Here brackets denote cylinders. Stationarity gives the integral identity, and successive prefixing gives the bounds.

### Recovery in time averages

For $k\ge1$ put $p_k=p_{k,0}$ and $F_k=I_0(k,0)s_0$. In the limiting joint law the time averages of each $F_k$ exist by Birkhoff's theorem. We claim that with probability at least $7/8$ they obey, simultaneously for all $k$,

$$
 \theta_k\,\overline F_k\ \ge\ p_k^2/2.
 \tag{3}
$$

The residuals $I_t(k,0)(s_t-p_k T_t(k,0))$ have conditional mean zero given the future and $\theta$. They are pairwise orthogonal in $L^2$, so their averages tend to zero in $L^2$ and their Birkhoff limit vanishes almost surely. The marker frequency is $p_k$ by the independent marker law. The limiting frequency of incorrectly predicted root sites has expectation at most $p_k e_{k,0}$ by (1). Except on an event of probability at most $4e_{k,0}$ this frequency is at most $p_k/4$. Therefore the signed average is at least $p_k(p_k-2p_k/4)$. Sum the exceptions over $k$. No claim that the marginal is ergodic is needed.

## 3. Realizing the future law by ordinary length

Work in $I=[0,2]$. For $n\ge0$ put $a_n=1+1/(n+1)$ and $\Delta_n=a_n-a_{n+1}=1/((n+1)(n+2))$. For each word $w$ of length $n$ assign a closed interval $I_w$ of length $a_n\nu[w]$, starting with $I_\varnothing=I$. In each interval put the four child intervals $I_{wb}$ in a fixed order with outer endpoints retained and three equal intervening gaps of length $\Delta_n\nu[w]/3$. Let $K$ be the nested intersection of the unions. The intervals shrink uniformly by (2), so the coding $\pi$ is a homeomorphism from one-sided sequences to $K$. Lebesgue length in $K\cap I_w$ equals $\nu[w]$ by summing the lengths at any later level and taking the limit. In particular $|K|=1$.

We show that prefixing $b$ on $K$ is induced by an increasing $C^1$ contraction $\phi_b:I\to I_b$ with strictly positive derivative. Prescribe its derivative $D_b$ on $K$ to be $q_b\circ\pi^{-1}$. For a gap in $I_w$ the desired average derivative is the length ratio to the corresponding gap in $I_{bw}$,

$$
 R=\frac{\Delta_{n+1}}{\Delta_n}\,\frac{\nu[bw]}{\nu[w]}
   =\frac{n+1}{n+3}\,\frac{\nu[bw]}{\nu[w]}\ \in [1/24,3/8].
$$

If the endpoint values are $l,r$, extend $D_b$ continuously by two linear ramps each of relative width $\tau=1/32$ joining the endpoints to a constant middle plateau of height

$$
 P=\frac{R-\tau(l+r)/2}{1-\tau}.
$$

The resulting mean is $R$, and all values are between $1/50$ and $1/2$. The oscillation from the prescribed endpoints tends uniformly to zero on gaps of growing depth. Indeed (2) makes the mass ratio a conditional average of a continuous function over $[w]$ and the prefactor tends to one. This gives continuity everywhere, including accumulation points of gaps.

Integrate $D_b$ from the left with initial value the left endpoint of $I_b$. The integral over $I_w\cap K$ equals $\nu[bw]$ by (2). The integrals over all descendant gaps including the gaps in $I_w$ equal their corresponding lengths in $I_{bw}$, totaling $(a_{n+1}-1)\nu[bw]$. Thus the integral on $I_w$ is exactly $|I_{bw}|$. This matches all intervals and gaps in order, and proves $\phi_b\pi(x)=\pi(bx)$. Extend each map to a slightly larger interval by continuing the endpoint derivatives constantly. The four images of this enlarged interval can still be taken disjoint.

## 4. A planar diffeomorphism

On disjoint vertical rectangles $I_b\times I$ prescribe

$$
 f(x,y)=(\phi_b^{-1}(x),\phi_b(y)).
$$

These are orientation-preserving product diffeomorphisms to the disjoint horizontal rectangles $I\times I_b$, prescribed on neighborhoods using the extensions.

For clarity, one can realize all these prescriptions by one compactly supported plane diffeomorphism. First take the increasing affine product maps between the corresponding rectangles. To extend them, shrink all the source rectangles by a common very small homothety about their respective centers. Move the resulting tiny rectangles by translations to the target centers through distinct intermediate parking points, and then expand each coordinate to its final target size about its center. The center paths may be chosen first, moving one center at a time along smooth paths avoiding all stationary centers, via parking points disjoint from both finite lists. Compactness gives room for all small rectangles. The contractions and expansions take place in disjoint enlarged source or target rectangles. Each motion is realized by the time-dependent affine velocity field of that motion, smoothly cut off outside a neighborhood of its track and equal to that velocity near the moving rectangles. The composition agrees with the affine prescriptions on neighborhoods. To correct in each disjoint target neighborhood, the remaining map is a product of two increasing $C^1$ interval diffeomorphisms onto themselves. Interpolate each coordinate linearly from the identity to its map, with strictly positive derivative throughout. On slightly enlarged intervals this gives a $C^1$ spatial velocity field by composing the time derivative with the inverse interpolation. Its smooth spatial cutoff in the target neighborhood, equal to one along the tracks of a slightly enlarged rectangle, extends the correction by its flow. This proves the extension assertion.

Then $H=K\times K$ has area one and is conjugate to the two-sided shift. The first coordinate codes the future including time zero and the second codes the past in reverse order. The diagonal derivatives expand horizontally by at least two and contract vertically by at least a factor two. To see local maximality, use as neighborhood the union of enlarged open vertical strips $\phi_b(I^+)\times I^+$ with $I^+$ slightly enlarging $I$, within the prescribed charts. Any full orbit staying there has bounded coordinates. Iterating the contraction equations from the future for $x$ and from the past for $y$ determines both coordinates uniquely from its symbols, so it belongs to $H$.

## 5. Quantization in Euclidean distance

Under normalized area on $H$, the future has exactly law $\nu$ by §3. We may sample this future jointly with $\theta$ as in §2, and the initial past independently with law $\nu$. In particular the sampled past need not have the conditional law of a stationary past. This causes no change in the forward averages of $F_k$, which depend only on the future.

On $H$, $F_k$ depends on the first $L_{k,0}+1$ future symbols. If two such prefixes differ, at their first split they have a horizontal gap at least

$$
 \frac{8^{-L_{k,0}}}{3(L_{k,0}+1)(L_{k,0}+2)}
$$

by (2). Since $|F_k|\le1$ this gives $\operatorname{Lip}(F_k)\le C k^8$ for a common $C$: use $L_{k,0}\le2\log_2(2k)+1$. Also $p_k\ge 1/(8k^2)$.

For each $K_0\ge1$ there is thus a radius $\rho=c_0 K_0^{-12}$ with an absolute $c_0>0$ such that if (3) holds, any probability $\zeta$ within $\rho$ of the empirical measure for sufficiently large time recovers the first $K_0$ signs by the signs of $\int F_k\,d\zeta$. Indeed the empirical signed means eventually exceed $p_k^2/3$ for this finite list, and the perturbation is bounded by $C k^8\rho<p_k^2/4$ by the coupling definition of $W_1$.

Any collection of $m$ probabilities can therefore cover at most $m$ of the $2^{K_0}$ sign patterns in this sense. The hidden signs are independent and fair, even though the good event in (3) can depend on them. By the union bound and Fatou's lemma the liminf of the mean nearest distance is at least

$$
 \rho(7/8-m\,2^{-K_0}).
$$

In particular for $m\le 2^{K_0-1}$ it is at least $3\rho/8$. Taking $K_0=\lfloor(c_0/(4\varepsilon))^{1/12}\rfloor$ proves the claimed growth. The argument concerns one fixed planar system for all precisions.
