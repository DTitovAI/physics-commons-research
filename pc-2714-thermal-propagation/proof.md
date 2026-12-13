# Propagation at arbitrary fixed temperature in a power-law spin chain

**PC-2714. Denis Titov, Independent researcher. Partial answer.**

## 1. The time scale

Take a finite interval of the integers with site dimension $q$, self-adjoint one-site terms of norm at most $J$, and two-site terms of norm at most $J|i-j|^{-\alpha}$, $2<\alpha<3$. Write $H$ for their sum and $\rho=e^{-\beta H}/Z$ for a fixed $0<\beta<\infty$. Write $\tau_t(A)=e^{itH}Ae^{-itH}$, $\langle X\rangle=\operatorname{tr}(\rho X)$, $\|X\|$ for operator norm and $\|\cdot\|_p$ for ordinary Schatten norms.

**Theorem.** There are constants $c,C,\nu>0$, depending only on $\alpha,J,q,\beta$, such that for single-site contractions $A,B$ at distance $r\ge 2$,

$$
 \left\|\rho^{1/4}[\tau_t(A),B]\rho^{1/4}\right\|_2
 \le C r^{-\nu}
 \quad\text{if}\quad
 |t|\le \frac{c r}{(\log(2+r))^{3-\alpha}} .                 \tag{1}
$$

The constants are independent of the length of the chain, disorder, signs, boundary positions and local fields within the stated bounds. In particular every fixed error tolerance admits the same time scale, with an adjusted constant. To handle the finitely many small distances use $\|[H,A]\|\le C$ and $[A,B]=0$. The remaining loss in (1) is unbounded for every allowed $\alpha$. The strictly linear statement is open in this argument.

The proof uses one external spin-chain input, the all-temperature clustering theorem of Kimura and Kuwahara. We give the concentration, thermal comparison, clipping and propagation arguments below. [Source notes](sources.md) explain the connection to the infinite-temperature work of Chen and Lucas and of Shou et al. Constants denoted by $C,c$ can change. When the allowed field bound is enlarged by a fixed amount constants may depend on that enlarged bound.

## 2. From weak clustering to ordinary Gaussian tails

For two disjoint, ordered subintervals at distance $d\ge1$ and observables on them we use

$$
 |\langle UV\rangle-\langle U\rangle\langle V\rangle|
     \le C (1+d)^{-\eta}\|U\|\|V\|,
 \qquad \eta=(\alpha-2)/2>0.                                 \tag{2}
$$

This follows from [Kimura and Kuwahara, Theorem 1, (19)](https://arxiv.org/abs/2403.11431) with envelope $(1+d)^{-\alpha}$, absorbing the powers of the logarithm. Their correlation is (10). We use the estimate only for separated intervals, with no volume prefactor. The tail sums in their (5) for powers zero and one converge with the required bounds by $\alpha>2$. Their positivity and sign convention is obtained by termwise scalar shifts of $-H$ with at most doubled strength. The estimate applies also to intervals with arbitrary bounded changes of the one-site fields. This uniformity is important below.

Let $X=\sum_{i\in I} X_i$ for a subinterval $I$ of length $n$, with self-adjoint single-site contractions $X_i$, possibly zero. We will prove

$$
 \operatorname{Var}_\rho X\le Cn,\qquad
 \Pr_\rho(|X-\langle X\rangle|\ge a)\le 2e^{-c a^2/n},         \tag{3}
$$

where probability means the trace against the spectral projection. The Hamiltonian can act on a much longer chain.

### 2.1 Transferring a variance estimate to the measured distribution

Suppose uniformly $\operatorname{Var}X\le C n^p$, $1\le p\le2$, for each fixed bound on the fields. This holds initially for $p=2$. For real $|\lambda|\le1$ set

$$
 F(\lambda)=\log\operatorname{tr}\exp(\log\rho+\lambda X),
 \qquad M=\operatorname{tr}(\rho e^{\lambda X}).
$$

The second derivative of $F$ is the Duhamel variance of $X$ under the tilted Gibbs state, at most the ordinary variance. Indeed, differentiating the exponential under the trace gives the integral of $\operatorname{tr}(\sigma^s Y\sigma^{1-s}Y)$ for $0\le s\le1$ with $Y=X-\operatorname{tr}(\sigma X)$. In the eigenbasis of $\sigma$ use weighted arithmetic-geometric mean on its two eigenvalues. The tilt costs at most $1/\beta$ in each local field. Consequently $F(\lambda)\le\lambda\langle X\rangle+C n^p\lambda^2$.

For the required **upper** bound on $\log M$, define $D_0=e^{\lambda X/2}$ and

$$
 \sigma=D_0\rho D_0/M,\qquad
 \omega=\rho^{1/2}D_0^2\rho^{1/2}/M .
$$

These states have the same spectrum. In an eigenbasis $|j\rangle$ of $X$ with values $x_j$, $\rho$ and $\omega$ are mixtures of the same pure states $\rho^{1/2}|j\rangle/\sqrt{p_j}$ with probabilities $p_j=\langle j|\rho|j\rangle$ and $p_j e^{\lambda x_j}/M$ respectively. Data processing for relative entropy under preparation gives

$$
 D(\omega\Vert\rho)\le\lambda\operatorname{tr}(\sigma X)-\log M .
$$

The Gibbs variational inequality $F\ge \lambda\operatorname{tr}(\sigma X)-D(\sigma\Vert\rho)$ and equality of entropies give

$$
 \log M\le F+\beta\operatorname{tr}(H(\sigma-\omega)).
$$

Using $[H,\rho]=0$ and cyclicity, the last trace is

$$
 \operatorname{tr}\sigma\left(H-\tfrac12(D_0HD_0^{-1}+D_0^{-1}HD_0)\right).
$$

For any term touching $I$ only its one or two sites contribute to conjugation. The linear parts cancel and the even series from second order is bounded by $C\lambda^2$ times the term norm since the local sum has norm at most two. The sum of touching norms is $O(n)$. This proves $\log M\le\lambda\langle X\rangle+C n^p\lambda^2$. Optimizing for both signs yields the second bound in (3) with $n^p$ in place of $n$. Indeed $a\le 2n$ suffices and the quadratic constant can be enlarged so the optimizing tilt is at most one.

### 2.2 Improving the exponent

Take $p$ as above. In $I$ omit a middle strip of length $\lceil n^{1/4}\rceil$, leaving two intervals of lengths at most $\lfloor n/2\rfloor$. Denote the centered sums on them by $U,V$. Clipping each to $[-T,T]$ with $T=K n^{p/2}\sqrt{\log(2+n)}$ costs $O(n^{-4})$ in covariance for sufficiently large fixed $K$ by the preceding tails and the trivial operator bounds. The clipped observables remain supported on the two intervals. Thus (2) gives

$$
 |\langle UV\rangle|\le C n^{p-\eta/4}\log(2+n)+C n^{-4}.
$$

The strip changes the variance by at most $C(n^{p/2+1/4}+n^{1/2})$ by Cauchy-Schwarz. With $\delta=\min(1/8,\eta/8)$ the variance on $I$ is bounded by the sum of the two smaller variances plus $C n^{p-\delta}$. Summing on the binary subdivision tree gives $O(n^{p-\delta})$ if $p-\delta>1$, $O(n\log(2+n))$ at equality and $O(n)$ otherwise. Thus whenever $p\ge 1+\delta$ one can reduce $p$ by at least $\delta/2$. For $1<p<1+\delta$ a final step gives one. The induction is for every fixed field bound, so the finite sequence of enlargements in Section 2.1 is harmless. Apply that section once more at $p=1$ to obtain (3).

## 3. Thermal comparison across one cut and after local operations

A short imaginary-time estimate suffices, whatever the value of $\beta$. Let $\Lambda$ bound the sum of term norms incident on any site. For $Y$ supported on one or two sites,

$$
 \|\operatorname{ad}_H^m Y\|\le (2\Lambda)^m(m+1)!\,\|Y\|.
$$

Indeed each commutator in a word adds at most one site, and the sum of available incident norms at a step with $j$ sites is at most $j\Lambda$. Consequently $\|e^{uH}Ye^{-uH}\|\le C\|Y\|$ for all sufficiently small $|u|$ uniformly in the chain. The same bound holds with any subset of terms deleted.

Fix $0<s<1/2$ so that $s\beta$ is in this interval. If $H_0$ severs a single cut, the total norm sum of deleted interactions is at most $J\sum_{d\ge1}d^{1-\alpha}<\infty$. Differentiating $e^{uH_0} e^{-uH}$, its left generator is $e^{uH_0}(H_0-H)e^{-uH_0}$ of bounded norm. Integration and the bounded log partition function difference (by the variational principle) show for $\sigma=e^{-\beta H_0}/Z_0$ that

$$
 \|\sigma^{-s}\rho^s\|\le C.
$$

For every projection $P$, Schatten Hölder therefore gives

$$
 \|P\rho^{1/2}\|_2
 \le\|P\sigma^s\|_{1/s}\|\sigma^{-s}\rho^s\|
        \|\rho^{1/2-s}\|_{1/(1/2-s)}
 \le C(\operatorname{tr}P\sigma)^s.                           \tag{4}
$$

For the last step, diagonalize the compression $P\sigma^{2s}P$ on its range and apply scalar Jensen to each eigenvector with exponent $1/(2s)$. The sum of these powers is at most $\operatorname{tr}P\sigma$.

We will also use the following version for local operations. Let $K$ be a product of at most four single-site contractions each evolved by $H$ for any real time, positive or negative. Then $\|\rho^{-s}K\rho^s\|\le C$ by the short imaginary-time estimate since real evolution commutes with the conjugation. If $\|D\|\le2$ and $u=\|D\sqrt\rho\|_2\le1$, then

$$
 \|DK\sqrt\rho\|_2\le C u^s.                                  \tag{5}
$$

Indeed for $u>0$ let $P$ be the spectral projection of $|D|$ above $\sqrt u$. Then $\operatorname{tr}(P\rho)\le u$. Factoring $PK\sqrt\rho=P\rho^s(\rho^{-s}K\rho^s)\rho^{1/2-s}$ as in (4) bounds its norm by $Cu^s$. The complementary term costs at most $\sqrt u$. Faithfulness handles $u=0$. This argument never requires a chain-length bound on a full imaginary-time evolution.

## 4. A centered block pair and its spectral cutoff

Split the pairs by dyadic distance $L\le j-i<2L$, $L=1,2,4,\ldots$. Use aligned intervals of length $L$ at each scale. The endpoints belong to different intervals, separated by one or two block indices. Fix a Hermitian local basis of contractions and expand each interaction in that basis, with real coefficients bounded by $C L^{-\alpha}$ by fixed dimensionality. Treat each pair of basis labels separately.

For a block pair choose a cut between the two intervals, with product Gibbs state $\sigma$ from Section 3. Subtract from each basis observable its expectation **in this cut state**. Expand the product exactly, putting the scalar and one-site parts aside. These one-site terms have bounded total strength per site since all coefficients are absolutely summable there. One remaining self-adjoint block, allowing arbitrary subsets of pairs by zero coefficients, is

$$
 X=L^{-\alpha}\sum_{i,j} a_{ij} U_i V_j,
 \quad |a_{ij}|\le C,\quad \|U_i\|,\|V_j\|\le2 .
$$

Within this fixed pair of labels all $U_i,V_j$ commute. The joint measured law under $\sigma$ is a product across the cut. For any $z\ge1$, (3) and a union bound put every sum $\sum_i a_{ij}U_i$ in $[-C\sqrt{Lz},C\sqrt{Lz}]$ except with probability at most $2L e^{-z}$. Given the left outcomes in this event of large probability, apply (3) again on the right, dividing the coefficients by $C\sqrt{Lz}$ and allowing another failure probability $2e^{-z}$. Thus

$$
 \Pr_\sigma(|X|>C L^{1-\alpha}z)\le 2(L+1)e^{-z},
 \qquad
 \Pr_\rho(|X|>C L^{1-\alpha}z)\le C'((L+1)e^{-z})^{2s}.      \tag{6}
$$

Here probabilities refer to spectral projections and the last bound uses (4). The factor $L$ costs at most a logarithm. In particular, by tail integration and $\|X\|\le C L^{2-\alpha}$,

$$
 \|X\sqrt\rho\|_2\le C L^{1-\alpha}\log(2+L).
                                                               \tag{7}
$$

If $L\le r$, replace $X$ by its spectral clipping to $[-C_* L^{1-\alpha}\log(2+r),C_* L^{1-\alpha}\log(2+r)]$. The change times $\sqrt\rho$ has Hilbert-Schmidt norm at most $r^{-6}$, for large $r$, by (6) with sufficiently large $C_*$. Each clipped term has the original block support and norm at most

$$
 g_L=C\min(L^{2-\alpha},\ L^{1-\alpha}\log(2+r)).            \tag{8}
$$

The clipping is **separate for each pair of basis labels**. We need no commutativity across labels or blocks and no control on products of their tails.

## 5. Propagation in operator norm with variable block sizes

We prove the deterministic estimate needed for the clipped chain. The key is to lose a factor approaching **one** in the velocity as the scale ratio increases.

Write $I[n]$ for an interval enlarged by $n$ sites on both sides, clipped at chain ends. For $A$ initially supported in $I$, measure the cost of a decomposition of its evolved version into $A_n$ supported on $I[n]$ by $\sum_{n\ge0}e^{n/b}\|A_n\|$ at length $b\ge1$. A bound on cost means that there exists such a decomposition. One can restrict indices to the chain length, so minima exist. Decompositions compose by addition of radii, with cost bounds multiplying. Operator norms are bounded by unweighted costs.

Say a Hamiltonian $F$ has parameters $(b,v)$ if, for all intervals, observables and signed times, there is a decomposition at length $b$ of cost at most $2e^{v|t|/b}\|A\|$. A sum of on-site terms has parameters $(1,1)$.

### 5.1 An interval boundary estimate

Suppose a time-dependent generator is a sum of terms with assigned containing intervals $J$ of diameter $d_J$ (counting multiplicity). Suppose at each cut, uniformly in time,

$$
 \sum_{J\text{ crossing the cut}} e^{d_J/B}\|K_J(t)\|\le M.
$$

Conjugation for duration $t\ge0$ then costs at most $e^{4Mt}\|A\|$ at length $B$. Indeed propagate first with only terms contained in $I$ or disjoint from $I$. This preserves support in $I$ and norm. Duhamel's formula leaves an integral with one commutator with a crossing term and the full evolution for the remaining time. The term touches one of two boundaries, costs at most $2\|K_J\|$ times the incoming norm and enlarges the radius by at most $d_J$. Iterate from the enlarged interval. The ordered integrals have total weighted cost bounded by the series for $e^{4Mt}$. The remainder vanishes by the same factorial bound using full norm preservation on the last leg. This works for either sign and reversed ordering of the generator.

### 5.2 Adding many terms at one coarser scale

Let $B/b=R$ be sufficiently large, with $b,B$ integers. Suppose $F$ has parameters $(b,v)$ with $v\ge1$. Add a sum $G$ of terms anchored in consecutive grid cells of size $B$. All terms anchored at a cell are supported within that cell enlarged by $C_0B$ and have total norm at most $g$ per cell. We claim parameters $(B,v')$ for $F+G$ with

$$
 v'=\left(1+C\frac{1+\log R}{R}\right)v+C B g.               \tag{9}
$$

Constants here depend only on $C_0$. First consider an interval observable of norm one after time $u$ under $F$. Its error on projecting by normalized partial trace to $I[n]$ is at most $4e^{(v|u|-n)/b}$ by the old cost bound and contractivity. Start with the projection at $n_0=\lceil v|u|+b\log R\rceil$. Its norm is at most one. Take successive differences at $n_0+jb$, $j\ge1$. Their norms are bounded by $8R^{-1}e^{-(j-1)}$. Thus the new cost at length $B$ is at most

$$
 e^{v|u|/B}\exp\left(C_1(1+\log R)/R\right).
$$

Next restrict $|u|\le B/v$. Write the full propagator as the $F$ propagator times the interaction propagator, whose generator consists of $F$-evolved terms of $G$. For each cell combine the anchored terms, and take partial trace projections of this evolved sum onto its original containing interval enlarged first by $2B$, then in further increments of $B$. The first term costs norm at most $g$, and the $j$-th difference, $j\ge1$, at most $8g e^{-jR}$ by the projection error just proved at the old length. Containing diameters are at most $(2C_0+5+2j)B$. At each cut at most $C(C_0+1+j)$ cells contribute at index $j$. Hence Section 5.1 applies with $M\le C_2 g$, by summing the weighted series, uniformly for all sufficiently large $R$. Apply the interaction conjugation to the $F$-evolved observable. Its extra cost factor is at most $e^{4C_2g|u|}$.

Divide any time into at most $1+v|t|/B$ such segments. Composing the bounds gives (9), because $\exp(C_1(1+\log R)/R)\le2$ for sufficiently large $R$. The prefactor two in the definition is restored at each induction, with no accumulation of fixed factors in the velocity.

### 5.3 Summing the scales

Suppose all pair blocks at dyadic scales $L<L_c$ satisfy (8), with boundedly many terms per cell, diameter at most $3L$. Here $L_c$ will be a dyadic power of order $r^\gamma$, $2/\alpha<\gamma<1$. The initial Hamiltonian includes arbitrary single-site terms. Group layers $b\le L<B$ in an application of (9). Assign their left cells to grid cells of length $B$ on the same grid origin, so $C_0$ is absolute. With $D=\log(2+r)$ one can use

$$
 g\le C\sum_{b\le L<B\ {\rm dyadic}} (B/L)g_L
      \le C B\min(b^{1-\alpha},D b^{-\alpha}).
                                                               \tag{10}
$$

Here take $b,B$ dyadic. Choose a fixed dyadic ratio $R_0$ large enough for (9) and $1+C(1+\log R_0)/R_0<R_0^{3-\alpha}$. Repeatedly take $B=R_0 b$ starting at one until reaching $b_*\in[D,R_0D)$. At these steps $B g\le C R_0^2 b^{3-\alpha}$, so the geometric recursion gives $v_*\le C D^{3-\alpha}$.

Above $b_*$ take successive dyadic ratios $R_j$ between $R_0(j+1)^2$ and $2R_0(j+1)^2$, $j=1,2,\ldots$. The product of the multiplicative factors in (9) converges since $\sum_j(1+\log R_j)/R_j<\infty$. By (10) the additive costs sum to at most

$$
 C D\sum_{j\ge1}R_j^2(b_*R_1\cdots R_{j-1})^{2-\alpha}
 \le C D^{3-\alpha}.
$$

Stop at the first length $B_f\ge L_c$, using zero terms for unused layers. There are at most $O(\log r)$ steps, hence $B_f\le C L_c(1+\log r)^2$. All estimates are for sufficiently large $r$. The final parameters have velocity at most $C D^{3-\alpha}$. In particular **no power of $r$ is lost in the scale changes**.

## 6. Localizing the change of Hamiltonian

Let $\Omega$ be the intersection of the chain with the interval of radius $\lfloor r/2\rfloor$ about the site of $A$. Take $L_c$ dyadic in $[r^\gamma,2r^\gamma)$ with $\gamma=(1+2/\alpha)/2$. We take $r$ sufficiently large that $2L_c<r/8$. Form a surrogate $\widetilde H$ as follows.

* For $L\ge L_c$ and edges with at least one endpoint in $\Omega$, make the centered decomposition of Section 4. Retain the scalar and single-site pieces and **delete only** the centered blocks.
* For $L<L_c$ with both endpoints inside $\Omega$, make the same decomposition, keeping scalar and single-site pieces and clipping centered blocks by (8).
* Leave all other interactions unchanged, including short boundary edges and exterior interactions of arbitrary length.

There are at most $C(1+r/L)$ affected blocks per dyadic scale, including all labels. Edges missing from a block are represented by zero coefficients before centering. In particular the number of affected short blocks summed over scales is $O(r)$. The triangle inequality, (7) and the clipping error give

$$
 E:=\|(H-\widetilde H)\sqrt\rho\|_2
 \le C r^{-5}+C\sum_{L\ge L_c\ {\rm dyadic}}(1+r/L)L^{1-\alpha}\log(2+L)
 \le C(r^{-5}+r L_c^{-\alpha}\log(2+r)).
                                                               \tag{11}
$$

This bound is uniform even if the original chain extends arbitrarily far outside $\Omega$. We used $L_c\le r$ and geometric summation on the unbounded dyadic tail.

Delete temporarily the remaining crossing interactions of $\widetilde H$ to get decoupled interior and exterior evolution. Section 5 applies to the interior. Scalar terms can be dropped. The one-site parts from the centering are assigned to their own sites. All remaining crossing edges have length less than $2 L_c$, with total norm at most $2J\sum_{n\ge1} n^{1-\alpha}$. They have interior endpoints at distance at least $r/3$ from the site of $A$. An endpoint of the original chain inside the radius creates no extra edge. On the time range of (1), choose $c$ small enough that $v|t|\le r/8$. The interval cost at length $B_f$ bounds the sum of norms of the evolved interior pieces of radius at least $r/4$ by $2e^{-r/(8 B_f)}$. Smaller pieces commute with every crossing edge. Duhamel comparison to the decoupled evolution, which commutes with $B$ on this observable, now gives

$$
 \|[\widetilde\tau_t(A),B]\|\le C |t| e^{-r/(8 B_f)}.           \tag{12}
$$

This is smaller than every inverse power of $r$ since $B_f\le C r^\gamma(1+\log r)^2$, $\gamma<1$.

## 7. Returning to the specified Gibbs norm

Put $U=e^{-itH}$ and $\widetilde U=e^{-it\widetilde H}$. Duhamel's formula with the exact dynamics on the right and $[U,\rho]=0$ gives, for either choice of sign,

$$
 \|(U^{\pm1}-\widetilde U^{\pm1})\sqrt\rho\|_2
 \le |t|E \le C (r^{-4}+r^{2-\alpha\gamma}\log(2+r)).
$$

Here $\alpha\gamma-2=(\alpha-2)/2>0$. The difference of the two commutators can be expanded by replacing the unitaries in each word **from left to right**. For example

$$
 U^*AUB-\widetilde U^* A\widetilde U B
 =(U^*-\widetilde U^*)AUB+\widetilde U^* A(U-\widetilde U)B .
$$

All factors on the left of each difference are contractions. In the right suffix move all exact unitaries to the right, leaving a product of at most two exactly evolved probes. The terminal unitary commutes through $\sqrt\rho$ and drops out in Hilbert-Schmidt norm. Equation (5) bounds the cost of each difference by $C(|t|E)^s$. The word with $B$ on the left has the same property. One never assumes invariance under the surrogate or submultiplicativity of a thermal norm.

Finally for any $Y$,

$$
 \|\rho^{1/4}Y\rho^{1/4}\|_2^2
 \le \tfrac12\left(\|Y\sqrt\rho\|_2^2+\|Y^*\sqrt\rho\|_2^2\right)
$$

by arithmetic-geometric mean on the eigenvalues of $\rho$. Apply the same bounds to the adjoint probes. Combining with (12) proves (1), for instance with $\nu=s(\alpha-2)/4$. This applies also to nonsymmetric single-site operators.

## 8. What the method still costs

In (8) coherent block norms of order $L^{2-\alpha}$ compete with a clipped size $L^{1-\alpha}\log(2+r)$. The largest velocity contribution is at $L$ comparable to $\log(2+r)$. The logarithm pays for rare events across many positions and times in (11). At $t$ proportional to $r$ the current uniform cutoff therefore fails to give (12). No lower bound against a strictly linear cone follows from this loss.
