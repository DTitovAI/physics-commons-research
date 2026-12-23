# A two-pulse measurement of a disordered point-gap index at one cut

## 1. System, readout and result

For [Physics Commons PC-2239](https://openrsi.foundation/openrsi-physics/commons/p/PC-002239/) we give a sufficient protocol and a calibration converse. The system is a one-dimensional passive linear lattice with $q<\infty$ amplitudes per cell, for example coupled damped classical resonators in a complex amplitude description. The free pulse obeys $i\dot x=H x$ on $\mathcal H=\ell^2(\mathbb Z;\mathbb C^q)$. Assume $H$ bounded and of finite range, with $(H-H^\dagger)/(2i)\le0$. We need coherent input masks, a reference arm or its numerical equivalent and phase-resolved detection. No translation, chiral, reciprocity or disorder-averaging assumption is made.

Fix a complex reference energy $z$ such that $h=H-zI$ has a bounded two-sided inverse. Use parameters
$$
 \|h^{-1}\|\le 1/\sigma,\qquad
 \max\left(\sup_i\sum_j\|h_{ij}\|,\ \sup_j\sum_i\|h_{ij}\|\right)\le M,
 \qquad h_{ij}=0\ \text{for } |i-j|>R .
$$
Here $\sigma>0$, and cell blocks have their operator norms. Let $P$ project onto cells $i\ge0$, $Q=I-P$. Use the oriented point-gap integer
$$
 \nu=-\operatorname{ind}(PhP:P\mathcal H\to P\mathcal H)
$$
with $+1$ for a one-cell right shift of one orbital. This is the cut formulation of winding. Compression has parametrix $Ph^{-1}P$ modulo trace class because $[P,h]$ is finite rank. For a periodic system, with right shift symbol $e^{ik}$, it is the winding of $\det h(k)$, as also follows below.

Choose a single duration $\tau>0$ with $\tau M<\log(3/2)$. Each launch $x$ gives the measured, reference-subtracted output
$$
 y=F x,\qquad F=\frac{e^{iz\tau}e^{-i\tau H}-I}{-i\tau}.
$$
Only passive propagation for time $\tau$ occurs in the lattice. The complex multiplier and subtraction are in the readout. Repeat the launch with **the same realization** masked to $Px$, and form
$$
 d=P y-FPx,\qquad
 S=\mathbb E[yy^\dagger],\qquad C=\mathbb E[d y^\dagger].
$$
The zero-mean launch ensemble has unknown second moment $m I\le\Sigma\le b I$ with $m>0$. This allows long-range correlations. In infinite volume one can first interpret launches by their second moments on square-summable test vectors. They need not have finite total power on an infinite line. Section 4 gives the finite experiment.

For the detector window $W=\{-w,\ldots,w-1\}$ use only the two measured covariance matrices on that window. A subscript $W$ denotes compression, and $\Pi$ is its projector. The response is
$$
 \mathcal R_W=\operatorname{Re}\operatorname{Tr}(C_W S_W^{-1}).
$$

**Theorem.** This response converges exponentially to $\nu$ as $w$ increases. The convergence is uniform for the specified bounds including arbitrary launch covariances in the stated range. Local perturbations preserving uniform point-gap and locality margins along a path preserve the limiting value. Explicit bounds below handle open boundaries, sample errors and rounding. Among bounded fixed linear counters on the complex relative response matrix, local constancy under arbitrary sufficiently small finite-support changes at a strictly passive sample forces a scalar trace counter. That converse uses the perturbation class specified in Section 5.

The two response matrices are directly estimable second moments, without solving for $H$, building a second lattice for its adjoint, or resolving a complex-frequency steady state. If $P\Sigma Q=0$, one can instead make independent runs with just one half excited at a time, with the correct marginal covariances. Let their output covariances be $S_+,S_-$. Then $S=S_++S_-$ and $C=PS-S_+$. The response reduces to
$$
 qw-\operatorname{Tr}\big[(S_+)_{W}((S_+)_{W}+(S_-)_{W})^{-1}\big].
$$
The trace here is real by similarity to a positive matrix. The paired mask protocol makes no independence assumption.

## 2. Why the normalization isolates an integer

The entire series gives $F=h g(h)$ with
$$
 g(h)=\sum_{l\ge0}\frac{(-i\tau h)^l}{(l+1)!},\qquad
 \|g(h)-I\|\le e^{\tau M}-1<1/2 .
$$
Thus $\|F^{-1}\|\le 2/\sigma$ and $F$ connects to $h$ by replacing $\tau$ by $s\tau$, $0\le s\le1$. The cut commutator is trace class throughout, by the series and the product rule for the commutator with $P$. The compression therefore stays Fredholm with fixed index.

Put $D=[P,F]F^{-1}=P-FPF^{-1}$. The measured correlations satisfy exactly
$$
 S=F\Sigma F^\dagger,\qquad C=[P,F]\Sigma F^\dagger=D S,\qquad
 S\ge a I,\qquad a=m\sigma^2/4 .
$$
Hence the relative matrix on the full line is independent of the launch covariance. The trace of $D$ equals $\nu$. For a direct sign check write $T=PFP$, $B=PF^{-1}P$ on the right half. The diagonal block traces of $D$ add to
$$
 \operatorname{Tr}(P-TB)-\operatorname{Tr}(QFPF^{-1}Q)
 =\operatorname{Tr}(P-TB)-\operatorname{Tr}(P-BT).
$$
Both remainders are trace class. The last expression equals $-\operatorname{ind}T$: replace $B$ by the inverse on the range with zero on its orthogonal complement. The replacement differs by trace class, as follows by multiplying $P-TB$ by the generalized inverse and accounting for the finite kernel. The change cancels by cyclicity, and the remainders become the two defect projections. With the stated Fourier convention in the periodic case, the same trace for $h$ is $\sum_n n\operatorname{tr}(h_n (h^{-1})_{-n})$ by counting crossed cells. This equals $(2\pi i)^{-1}\int\operatorname{tr}(h'(k)h(k)^{-1})\,dk$ with the prime denoting the momentum derivative. Jacobi's formula gives the determinant winding.

Fredholm homotopy proves stability, for example under finite-range changes of $H$ of operator norm less than $\sigma$ with enough slack in the pulse and passivity conditions. Bounds on individual couplings with fixed range and bounded degree give operator-norm bounds by row and column sums. No statement relies only on the distance of finite open-chain eigenvalues to $z$.

## 3. Invert only after selecting the detector window

Here are explicit conservative constants. Put
$$
 K(v)=\frac{\exp(\tau M e^{vR})-1}{\tau},\qquad K=K(0).
$$
Choose $v>0$ with $K(2v)-K<\sigma/4$. The weighted absolute block row and column sums of $F$ with weight $e^{v|i-j|}$ are at most $K(v)$, since $h^n$ has range $nR$ and sums bounded by $M^n$. Conjugating $F$ by the exponential of $2v$ times a bounded one-Lipschitz function of cell index changes it by norm at most $K(2v)-K$. This follows termwise from the weights $e^{2vnR}-1$ and the Schur bound. The deformed inverse has norm at most $4/\sigma$ by the Neumann series. Taking a capped distance from $j$ and then increasing the cap gives
$$
 \|(F^{-1})_{ij}\|\le(4/\sigma)e^{-2v|i-j|}.
$$

Let $r_i=|i+1/2|$. On each crossed pair $i,k$ one has $|i-k|=r_i+r_k$. Also $r_j\le r_k+|j-k|$. Consequently, with trace norm on cell blocks,
$$
 \sum_{ij}e^{v(r_i+r_j)}\|D_{ij}\|_1\le
 B_v=\frac{4q}{\sigma} K(2v)
 \left(\sum_i e^{-v r_i}\right)\left(\sum_n e^{-v|n|}\right).
$$
Indeed in each crossed row first sum $\|F_{ik}\|e^{v|i-k|}\le e^{-v r_i}\|F_{ik}\|e^{2v|i-k|}$ over $k$, and then use the inverse row bound. In particular the sum of trace norms of all blocks involving an unobserved cell is at most $B_v e^{-v w}$.

The decisive finite-section relation is
$$
 C_W S_W^{-1}=D_W+\Pi D(1-\Pi) S\Pi\,S_W^{-1}
$$
with the natural restriction of the rectangular product. Thus, since $\|S\|\le b K^2$,
$$
 |\mathcal R_W-\nu|\le B_v e^{-v w}(1+bK^2/a).
$$
This proof localizes the relative response. The launch covariance, the output covariance and their inverses may have long-range entries. The full open-boundary pulse matrix may even be singular.

## 4. Finite apparatus and error budget

Take a chain containing $W$ with a buffer on both sides, and the restriction of the chosen launch covariance. For the principal open truncation, extend the measurement rows by zero outside the chain. Suppose that for powers through $l$ their rows $\Pi h^n$ coincide with the bulk rows, as ensured by a buffer of at least $lR$ cells. More general terminations work under the same matching of these rows and a common row and column bound $M$. The two measured row maps for $y,d$ have norms bounded by $K,2K$, respectively. Their errors relative to the bulk maps have norms at most $\epsilon_l,2\epsilon_l$, with
$$
 \epsilon_l=\frac{2}{\tau}\sum_{n>l}\frac{(\tau M)^n}{n!}.
$$
The same comparison permits illumination of just the buffered region with the other inputs set to zero. Multiplying the two row maps against the covariance gives errors at most $2bK\epsilon_l$ in $S_W$ and $4bK\epsilon_l$ in $C_W$. This comparison is at fixed pulse time and requires no inverse on the finite chain.

Include additional measured operator-norm errors in the totals $e_S,e_C$ relative to the bulk window. If $e_S<a$, the inverse identity and $\|C_W\|\le2bK^2$ give
$$
 |\widehat{\mathcal R}_W-\nu|\le
 B_v e^{-vw}(1+bK^2/a)+
 \frac{2qw}{a-e_S}\left(e_C+\frac{2bK^2}{a}e_S\right).
$$
A bound strictly below $1/2$ certifies the nearest integer. Without sufficient precision the prescription abstains. For fixed target accuracy choose $w$ first and then the buffer and covariance accuracy. These choices can all be independent of the total chain length.

For example, let $R=q=1$, $M=1.42$, $\sigma=0.58$, $m=0.4$, $b=1.6$ and $\tau=0.21$. With $v=0.03$ one has $K<1.66$, $K(2v)<1.78$, $K(2v)-K<0.13$, both geometric sums below 67 and $B_v<56000$. Taking $w=800$ and $e_S,e_C\le10^{-8}$ gives a total bound below $0.14$. A buffer of 16 cells already makes the truncation contribution to either error smaller than $10^{-15}$ using the Taylor tail. These conservative choices illustrate the guarantee. Much smaller windows are tested in the accompanying code.

To make the statistical meaning explicit, consider independent proper complex Gaussian launches of the finite apparatus, paired on each repetition. Let $n=2qw$ and form empirical second moments with divisor $T$ for $T$ repetitions. For outputs $a_1,a_2$ equal to either $y_W$ or $d_W$, the mean squared Frobenius error of their empirical cross covariance is
$$
 T^{-1}\operatorname{Tr}\operatorname{Cov}(a_1)
           \operatorname{Tr}\operatorname{Cov}(a_2).
$$
This follows by expanding one squared entry using the two Gaussian pairings and subtracting the squared mean. Independence of the two outputs within a repetition is not required. Thus for empirical operator errors at most $u_S,u_C$ the failure probability is at most
$$
 \frac{n^2 b^2 K^4}{T}\big(u_S^{-2}+4u_C^{-2}\big)
$$
by Markov's inequality and a union bound. Add these tolerances to the truncation bounds. This is a sufficient sample estimate, possibly very costly. Detector biases or shot noise require separate calibration or a bound in the same error budget. A common invertible change of measured coordinates on both outputs in the window transforms the relative matrix by similarity, leaving its trace fixed.

## 5. A converse for calibration and failure tests

Let $B$ be any fixed bounded detector on the line. Consider
$$
 \mathcal R_B=\operatorname{Re}\operatorname{Tr}(B C S^{-1})
 =\operatorname{Re}\operatorname{Tr}(B(P-FPF^{-1})).
$$
For finite measurements take the compressed detector and relative matrix. Section 3 gives the corresponding limit since truncation is in trace norm. Suppose $H$ is strictly passive with a uniform margin, and $\tau M<\log(3/2)$ is strict. Allow arbitrary complex changes supported within any fixed finite interval, small enough to preserve passivity, the point gap and the pulse margin. The interval can vary from perturbation to perturbation. Each change is finite range. This converse is for this full local class without further symmetries, not for a fixed sparse hopping graph with restricted controls.

**Converse.** If $\mathcal R_B$ is constant in such a neighborhood, then $B=\lambda I$. Conversely these detectors give $(\operatorname{Re}\lambda)\nu$. For Hermitian counters normalized to read $+1$ on one right-moving channel, the unique choice is $I$.

**Proof.** In the trace-class norm the derivative of the pulse map is
$$
 DF_h(X)=X+\sum_{n\ge2}\frac{(-i\tau)^{n-1}}{n!}
 \sum_{j=0}^{n-1} h^j X h^{n-1-j}.
$$
The norm of the remainder as a map on trace class is at most $e^{\tau\|h\|}-1<1/2$. It follows that $DF_h$ is invertible on trace class. Finite-interval matrices are dense in trace class. Therefore $Y=DF_h(X)F^{-1}$ ranges over a dense subset there. Put $R_0=FPF^{-1}$. Its variation is $[Y,R_0]$. Local constancy for $X$ and $iX$ implies $\operatorname{Tr}([R_0,B]Y)=0$ and hence $[R_0,B]=0$. The same conclusion holds at every sufficiently small finite-interval perturbation, since the union of two finite intervals is contained in a finite interval. Differentiating this commutation relation once more gives
$$
 [[Y,R_0],B]=0
$$
for all trace-class $Y$ by continuity. Conjugate by $F^{-1}$. The transformed detector commutes with $P$, so it is block diagonal. It also commutes with every off-diagonal rank-one operator between the two halves. Applying these rank-one maps to arbitrary vectors shows both blocks must be the same scalar. This proves the converse. The argument relies on the freedom to vary in both complex directions in the interior of the passive class.

Several changes of measurement can therefore be checked independently.

* With a single right shift $h e_j=e_{j+1}$ and $z=-2i$, the lattice is strictly passive and $\nu=1$. The open $h$ is nilpotent. Its pulse filter is singular at any length. The bulk estimate still applies. An unnormalized covariance counter scales with the incident power and need not be quantized.
* On the same infinite shift the pulse is a forward shift times a power series in the shift with constant coefficient one. The inverse has only one backward step followed by nonnegative shifts, by the convergent inverse series. Thus $PDP$ is supported in its first column and $D_{00}=1$. A unitary rotation of cells 0 and 1 commutes with $P$ and conjugates $D$, varying the individual diagonal readouts while preserving their sum. For example a swap moves the first diagonal value to the second port. These are local gap-preserving changes.
* If the masked second launch is an independent copy rather than the same realization and the first protocol is used unchanged, the cross term vanishes. It then reports $\operatorname{Tr}P_W=qw$. The half-drive variant of Section 1 uses a different data combination. Loss of excitation in some modes can also destroy the covariance lower bound.

These tests delimit the observable. There is no universal plateau for arbitrary launch, readout or noise choices.

## 6. Relation to the earlier question

[Submission 2992](https://github.com/OpenRSI-Foundation/physics-commons/issues/2992) obtains a single-cut index for the integrated losses of a chiral input/drain model under a singular-value margin and a uniform drain rate. This solution changes the preparation and the measured quantity. It applies directly to general passive, finite-range, point-gapped one-dimensional amplitude dynamics, including disordered and nonnormal examples. It gives a short physical pulse protocol, a local covariance quotient, a controlled finite-apparatus limit and the above detector converse. It makes no claim that the previous loss observable itself continues to work throughout this class. See review.md for sources and scope.
