# A four-slab variance criterion for the ordered representative problem

Denis Titov · Independent researcher · PC-141 · YM-E9 · conditional partial result

## 1. What the test does

At a fixed spatial torus the vacuum vector can have arbitrarily small thermal probability. Even if the large-volume time curves are right, the inner mesh limits of the prescribed columns may fail. We give a sufficient test for obtaining **actual inner limits**, by modifying the columns by a vanishing ordered norm error. The test compares fluctuations of **energy-resolved matrices** with the purity of the thermal state. It uses at most four marked slabs at the original period, plus an unmarked doubled period. There is no lower bound on purity uniform in mesh or volume. Small purity makes the fluctuation test harder.

Theorem 2 and Corollary 3 give the criterion. Section 8 treats a self-adjoint example. Theorem 4 in §9 gives a separate obstruction for any preassigned finite range of marked periods, with sharp correction costs.

The result is for the selected-phase representative step of [YM-E9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E9/). It needs a matched target, the periodic tests below and a supply of local labels. None of those inputs is established here on the physical YM-D15 family. There is no mass-gap conclusion.

### Setup

Use index $k$ for the spatial tori and $N$ for the **full** mesh sequence on each. Write $a\to0$ for the spacing, $M$ for an even number of time steps, $Ma\to L_k$ and $L_k\to\infty$. The physical transfer $T$ is positive semidefinite, compact and normalized to have simple top eigenvalue one, vector $\Omega$. Use

$$
 Z=\operatorname{Tr}T^M,\quad \rho=T^M/Z,\quad p_0=1/Z,\quad
 Q=\operatorname{Tr}\rho^2,\quad \gamma=(1-Q)/Q.
$$

Assume traces at positive integer powers are finite. The argument only needs the products used below to exist with the stated trace and Hilbert-Schmidt properties. Put $H_N=-a^{-1}\log T$ in spectral notation, with energy $+\infty$ at the kernel. The index $k$ is suppressed. Let $b>0$, $l=\lfloor b/a\rfloor$ and $n=2l$. For a finite list of $d$ given slabs $A_i$ of common width $r$ in steps, use the columns

$$
 U_i=T^l A_i\Omega,\qquad V_i=(1-P_0)U_i,\qquad
 P_0=|\Omega\rangle\langle\Omega|.
$$

The slabs are bounded at each cutoff. Their norms may grow without bound. Use the centered calibration of the given local tests, including any subtractions inside the slabs. The omission estimate below charges even the vacuum part of $U$. Empty padding on the right equalizes widths without changing $U$. For each fixed list assume $ra$ bounded on the tail and sufficient room for the strictly positive margins below. A fixed positive buffer can be incorporated in the target. Applying the injective heat operator to a total family preserves totality on the invariant vacuum complement, since the adjoint has zero kernel there.

For prescribed continuum labels $\psi_i$ the conclusion will be linear representatives $J_{Nk}$, orthogonal to $\Omega$, with

$$
 \lim_k\limsup_N\|J_{Nk}v-V_{Nk}v\|=0,\qquad
 \lim_k\lim_{N,\,ma\to t}
 \langle J_{Nk}v,T^mJ_{Nk}w\rangle
 =\langle v,e^{-tH}w\rangle                                    \tag{1}
$$

on their algebraic span. Here $H$ is the continuum Hamiltonian. All $t\ge0$ and all nonnegative integer roundings are included, even sequences tending to time zero. For each fixed $k$ the inner limits exist. The representatives can use finite linear combinations of the centered columns and their forward time translates of duration at most any prescribed $\delta>0$. Coefficients and list lengths need not be uniformly bounded in the two limits.

## 2. A finite-lattice inequality

Use a real filter $f(E)=\sum_u c_u e^{-u E}$ with finitely many $0\le u<h$ for a fixed $h>0$. Put $u_N=2a\lfloor u/(2a)\rfloor$, and use $f_N$ with those rounded exponents. For an exponent $u$ put $v=n+u_N/a$ and $g_v=M/2-2r-v>0$. Define the block matrix on label space times physical space by

$$
 K(u)_{ij}=Z^{-1/2} T^{g_v/2} A_i^* T^v A_j T^{g_v/2},
 \qquad K_f=\sum_u c_u K(u).
$$

Use the Hilbert-Schmidt norm for matrices unless another norm is named. Denote partial trace over physical space by $\operatorname{tr}_s$, over labels by $\operatorname{tr}_d$, and ordinary matrix trace on the remaining space by $\operatorname{tr}$ when unambiguous. Form

$$
 D_f=\operatorname{tr}_s[(I\otimes\sqrt\rho)K_f],\quad
 R_f=K_f-D_f\otimes\sqrt\rho,\quad
 C_f=\operatorname{tr}_s R_f^2=\operatorname{tr}_s K_f^2-D_f^2,\quad
 c_f^{\rm sum}=\|\operatorname{tr}_d R_f\|_{\rm HS}^2.            \tag{2}
$$

In particular $C_f\succeq0$ even for signed filters. All these label data need only periodic traces. The single term in $D_f$ uses $Z^{-1}\operatorname{Tr}(T^{M-2r-v}A_i^*T^v A_j)$. A product of two blocks uses

$$
 Z^{-1}\operatorname{Tr}(T^z A_i^* T^v A_j T^z A_s^* T^{v'} A_t),
 \qquad z=(g_v+g_{v'})/2.
$$

Here $z$ is integral, even when the half margins were fractional. The last scalar in (2) uses the corresponding double sum over diagonal labels minus $(\operatorname{tr}D_f)^2$. Each expression uses total length $M$. With raw transfer top $\lambda_0$, a width-$r$ slab is divided by $\lambda_0^r$ in the formulas. Those factors cancel in the raw periodic ratios. Also $Q=Z_{\rm raw}(2M)/Z_{\rm raw}(M)^2$. No vacuum matrix element is an input to the test.

**Lemma 1.** Put $G_N(f)=U^* f_N(H_N)U$. Then

$$
 (G_N(f)-D_f)^2\preceq \frac{1-p_0}{p_0}C_f\preceq \gamma C_f,
 \qquad
 |\operatorname{tr}(G_N(f)-D_f)|^2\le\gamma c_f^{\rm sum}.         \tag{3}
$$

Indeed the vacuum compression of $K_f$ is $\sqrt{p_0}G_N(f)$. Each block of $R_f$ is Hilbert-Schmidt orthogonal to $\sqrt\rho$. Thus vacuum evaluation on it is pairing with $P_0-\sqrt{p_0}\sqrt\rho$, of squared norm $1-p_0$. Apply Cauchy-Schwarz to each row of $R_f x$ for any label vector $x$ and sum the squares. The sum of the squared block norms is $x^* C_f x$. The trace version applies the same argument to $\operatorname{tr}_d R_f$. Finally $Q\le p_0$ since the largest probability is $p_0$. This proves (3). In particular this is a bound on all complex linear combinations, including coherent cross terms.

A diagonal two-state example attains the first constant. Take $r=0$, $A=\operatorname{diag}(1,0)$, $f=1$. Then $G=1$, $D=p_0$, $C=p_0(1-p_0)$. For $p_0\downarrow1/2$ the purity replacement becomes sharp as well.

## 3. What has to be small

For a fixed $k,d$ choose a finite table of distinct positive energies $E_j$ and positive definite label matrices $B_j$. The table is independent of $N$. It may be chosen using periodic data. The following are hypotheses on that table, not an algorithm to find it. No assumption of a known lattice vacuum spectrum is needed. The table may approximate a continuous spectrum as $k$ grows.

Use the compact energy interval $X=[0,\infty]$ with coordinate $x=e^{-E}$. The value of a constant term at infinity is its constant value. For each $j$ choose real filters $f_{j,s}$ as in §2, uniformly bounded in $s$ on $X$ and tending pointwise there to the singleton indicator at $E_j$. Put $f_{*,s}=1-\sum_j f_{j,s}$. Such filters exist: take shrinking continuous tents in $x$ and approximate them uniformly to within $1/s$ by the allowed exponentials. In fact the span of $x^u$, $0<u<h$, is dense among continuous functions vanishing at $0$ in the $x$ coordinate. Any finite signed annihilating measure has Mellin transform zero on that interval, hence on $\Re u>0$ by analyticity. Its positive integer moments vanish, so by polynomial approximation it is supported at $x=0$. Duality proves the assertion. Coefficients may be very large. For each fixed filter, step rounding converges uniformly on $X$, since $e^{-uE}$ is uniformly continuous in the parameter away from $u=0$ and the constant term stays exact.

For each $j$, with $f=f_{j,s}$, require finite bounds
$$
 \limsup_s\limsup_N
 \left(\|(D_f-B_j)B_j^{-1/2}\|_{\rm HS}
        +\sqrt{\gamma\,\operatorname{tr}(B_j^{-1}C_f)}\right)
 \le e_j .                                                       \tag{4}
$$
For $f=f_{*,s}$ require
$$
 \limsup_s\limsup_N
 \left(\operatorname{tr}D_f+\sqrt{\gamma\, c_f^{\rm sum}}\right)
 \le r_* .                                                       \tag{5}
$$
Take $e_j,r_*\ge0$. These are exact limit tests. The large factor $\gamma$ stays **inside** the mesh limit. Bounds for a fixed number of lags or for each lag without control as the filter narrows do not suffice. Negative energy differences in the periodic traces have not been thrown away. The filters only have to approximate indicators on $X$, but (4) and (5) use the full periodic readings, including every reverse transition. Thus bad behavior on negative frequencies can make the test fail.

**Theorem 2 (finite table).** Under (4)–(5), one may replace $B_j$ by a fixed $0\preceq B'_j\preceq B_j$ with $\operatorname{tr}(B_j-B'_j)\le e_j^2$. There exist centered column maps $J_N$ made from the given list and arbitrarily short forward translates, on the entire fixed-$k$ sequence, such that
$$
 \limsup_N\|J_N-V\|_{\rm HS}^2\le r_*+4\sum_j e_j^2,\qquad
 \lim_{N,\,ma\to t}J_N^*T^m J_N=\sum_j e^{-tE_j} B'_j
 \quad(t\ge0).                                                   \tag{6}
$$
In particular the number of frequencies does not multiply the sum of the squared budgets. Neither a lower bound on the smallest retained eigenvalue uniform in $k$ nor a uniform thermal power sum is assumed.

**Corollary 3 (ordered representatives).** In a given reconstruction let the centered local labels modulo nulls have dense span in the vacuum complement. Assume an independent countable list with that span dense, using the specified lattice discretizations. For each fixed initial list on a tail of tori suppose there are tables as above with
$$
 r_*+\sum_j e_j^2\longrightarrow0,\qquad
 \sum_j e^{-tE_j}B_j\longrightarrow
  (\langle\psi_i,e^{-tH}\psi_l\rangle)_{il}
 \quad(t\ge0).                                                   \tag{7}
$$
Then (1) holds. It suffices to match at zero and a dense set of positive times: the bounded total trace controls the Lipschitz constants on each $t\ge t_0>0$ using $\sup_{E\ge0} E e^{-t_0 E}<\infty$. If a limiting diagonal at zero is positive the complement is nonzero. If every limiting diagonal tends to zero at large time, the vacuum is unique: $e^{-tH}$ tends strongly to the zero-energy projection, which then annihilates a total centered set. Positive table energies alone would not prove this, since they can approach zero.

Indeed choose list length increasing to infinity slowly enough that the total error tends to zero and matching holds to vanishing error on each finite prefix for the first finitely many test times in a countable dense list including zero. Use (6) for this one list at each $k$ and extend by zero on later basis labels. Empty padding leaves the original ground columns unchanged. The discarded trace bounds every entry of the table error uniformly in time. This proves the corollary with the mesh limit taken first. If the span is finite, keep the full list.

## 4. Proof of Theorem 2

**All possible mesh limits.** Put $\nu_N=U^*P_{H_N}(\cdot)U$ on $X$, a positive matrix measure. Its total trace stays bounded. Indeed fix any sufficiently large filter index $s$. For each $j$, (3) and the triangle inequality bound
$$
 \|(G_N(f)-B_j)B_j^{-1/2}\|_{\rm HS}
 \le \|(D_f-B_j)B_j^{-1/2}\|_{\rm HS}
        +\sqrt{\gamma\,\operatorname{tr}(B_j^{-1}C_f)} .
$$
In particular each selected trace is bounded on a mesh tail. The remaining trace is bounded above by (3) and (5). The filters sum to one exactly, including after rounding, which gives the bound. From any subsequence extract a weak limit $\nu$ on compact $X$. Write $G_j=\nu(\{E_j\})$. At fixed $s$ use uniform rounding convergence, then bounded convergence for $\nu$ as $s\to\infty$. We obtain simultaneously for **every** extraction
$$
 \|(G_j-B_j)B_j^{-1/2}\|_{\rm HS}\le e_j,\qquad
 \operatorname{tr}\nu(X\setminus\{E_j:\text{all }j\})\le r_* .    \tag{8}
$$
This last estimate includes zero and infinity. Using a different limit to estimate each missing part of the spectrum would not justify (8).

**Rank and correction.** For positive semidefinite $G$ and positive definite $B$,
$$
 \|\sqrt G-\sqrt B\|_{\rm HS}\le\|(G-B)B^{-1/2}\|_{\rm HS}.
$$
In the eigenbasis of $G$ on the left and of $B$ on the right the entries of the square-root difference are those of $G-B$ divided by $\sqrt{g_i}+\sqrt{b_j}$, which is at least $\sqrt{b_j}$. This argument does not assume commutation.

For $B=B_j$ keep the largest $r_j$ eigenvalues, with a fixed choice at ties, taking the **least** rank for which the omitted sum is at most $e_j^2$. Denote this truncation by $B'_j$. Every $G=G_j$ has rank at least $r_j$. Indeed, the squared distance of $\sqrt B$ to any matrix of rank $q$ is at least the tail of $B$ after rank $q$, by projection onto that matrix's kernel and the eigenvalue variational principle. Apply this to $\sqrt G$ and (8).

There is a label matrix $L_j$ with
$$
 (\sqrt G L_j)^*(\sqrt G L_j)=B'_j,\qquad
 \|\sqrt G L_j-\sqrt G\|_{\rm HS}\le 2 e_j.                      \tag{9}
$$
Choose an isometry from the support of $B'_j$ into the support of $G$ by extending the polar factor of $\sqrt G\sqrt{B'_j}$, and call it $W$. Use $\sqrt G L_j=W\sqrt{B'_j}$. The squared distance is
$\operatorname{tr}G+\operatorname{tr}B'_j-2\|\sqrt G\sqrt{B'_j}\|_1$
where the last norm is trace norm. This is at most $\|\sqrt G-\sqrt{B'_j}\|_{\rm HS}^2$ by the trace inequality. Now use the triangle inequality through $\sqrt B$. This includes rank zero. The weights $B'_j$ are common to all extractions. The matrices $L_j$ may be different and large.

**Realizing the columns.** In the extracted limit let $L(E)$ equal $L_j$ at $E_j$ and zero elsewhere. Then $L^*d\nu L$ is the fixed table $\nu'=\sum_j B'_j\delta_{E_j}$, and
$$
 \int_X\operatorname{tr}[(L-I)^*d\nu(L-I)]\le r_*+4\sum_j e_j^2=:D .
$$
Approximate $L$ entrywise in $L^2(\operatorname{tr}\nu)$ by continuous tents supported away from both endpoints, then uniformly approximate those functions by matrices $P(E)$ of finite sums of $e^{-uE}$ with $0<u<\delta$. Enforce $P(0)=0$ in energy by subtracting the value at zero times one fixed such exponential. This costs at most the previous uniform error again. Use the **same coefficients** after rounding, so $P_N(0)=0$ exactly. For each fixed polynomial and sufficiently fine mesh, the column matrix
$$
 J_N(P)=\sum_u T^{\lfloor u/a\rfloor}U P_u
       =\sum_u T^{\lfloor u/a\rfloor}V P_u
 \quad\text{if }P(E)=\sum_u e^{-uE}P_u
$$
is centered. Its spectral matrix measure is $P_N^*d\nu_N P_N$. Its squared distance to $V$ is bounded by its squared distance to $U$, since $V$ is the centered projection of $U$. The latter distance is the integral with $P_N-I$ in place of $L-I$. Along the extraction, for fixed $P$, those measures converge weakly to $P^*d\nu P$ and the integrals converge. Taking the approximations closer to $L$ makes the limit measures approach $\nu'$ in total variation entrywise and the limiting integrals approach the displayed cost, by Cauchy-Schwarz.

To pass from this argument to a single sequence, metrize weak convergence of finite positive matrix measures on $X$ by tests from a countable uniformly dense list in the continuous unit ball, including the constant, with summable weights and capped entry errors. For each $\epsilon>0$ every sufficiently fine mesh admits a polynomial giving distance below $\epsilon$ to $\nu'$ and squared correction below $D+\epsilon$. Otherwise a bad subsequence has an extraction as above, on which one fixed approximant succeeds eventually. Choose tolerances tending to zero slowly. This argument avoids applying an unstable inverse of a prelimit Gram matrix.

The resulting measures converge weakly to a finite table at finite energies. For $ma\to t>0$ the kernels converge uniformly on $X$. For $ma\to0$, including $m=0$, the mass above any fixed energy strictly beyond the last table entry tends to zero, and convergence to one is uniform below that cutoff. This gives (6). In particular no zero-time norm loss was hidden by positive-time convergence.

## 5. A sequence with vanishing purity and no unmodified inner limit

This is a finite-dimensional transfer example for the implication, not a Wilson model. Choose
$$
 a=(\log 2)/N,\quad M=2kN,\quad b=\log 2,\quad k\ge4,\quad
 q=4^{-k},\quad \epsilon_k=1/k .
$$
Take $N$ copies indexed by $i=0,\ldots,N-1$, each with levels $m=0,\ldots,N$ of energy $m+s_i$, with $s_0=0$ and $s_i=1/N$ otherwise. Use $T=\exp(-aH_N)$. There is a unique top vector $(0,0)$. A zero-width slab raises $m$ by one, killing $m=N$, with squared amplitude $1+(-1)^N\epsilon_k$ in copy zero and one elsewhere. The observed column is centered and has squared norm $(1+(-1)^N\epsilon_k)/4$. It has no literal inner norm limit at any fixed $k$.

The thermal distribution is a product. The probability of copy zero is $w=[1+(N-1)q^{1/N}]^{-1}$, and the level probabilities are proportional to $q^m$. Thus $Nw\to1$, $Np_0\to1-q$, and
$$
 NQ\longrightarrow(1-q)/(1+q).
$$
For the spectator factor the purity is $w^2[1+(N-1)q^{2/N}]$, and for the level factor it is $(1-q)^2(1-q^{2N+2})/[(1-q^{N+1})^2(1-q^2)]$. The last equality follows by multiplying the purities of the two factors. At each fixed $k$, **both** $p_0$ and $Q$ tend to zero.

For every filter the operator $K_f$ is diagonal with entries $\sqrt{\rho_{im}} f_N(1) X_{im}/4$, where
$$
 X_{im}=(1+(-1)^N\epsilon_k\,1_{i=0})1_{m<N}.
$$
In particular $D_f=f_N(1)\mathbb E X/4$ and $C_f=f_N(1)^2\operatorname{Var}(X)/16$. The means tend to one for $X$, and $N\operatorname{Var}(X)\to\epsilon_k^2$: before cutting the last level the variance is $w(1-w)\epsilon_k^2$, and the change is $O(q^N)$ at fixed $k$. Use the one-entry table $E_1=1$, $B_1=1/4$. For each fixed filter $f_N(1)\to f(1)$, and the indicator sequence has $f(1)\to1$. The omitted test has limiting response zero. Thus (4)–(5) hold with
$$
 r_*=0,\qquad e_1^2=\frac{1+q}{1-q}\frac{\epsilon_k^2}{4}.
$$
The target can be the vacuum and one unit-energy excitation with centered label of norm $1/2$. Here the table keeps its rank. As an independent check, division of the original column by $\sqrt{1+(-1)^N\epsilon_k}$ gives exact agreement of the norm and the time curve at the realized times with ordered norm change tending to zero. Such division uses ground information in this illustration only. The variance test did not require it.

## 6. A near miss and two other boundaries

Keep $a,M,b$ as above. On alternating meshes use just two levels $0$ and $\lambda_N$, with $\lambda_N=1$ or $1+1/k$. A raising slab with amplitude $e^{b\lambda_N}/2$ gives the same squared norm $1/4$ in both cases. At each fixed time $t$ the two limiting time curves differ by at most $t/(4k)$ and have the same outer limit. Yet any centered representatives with actual inner limits at zero and at time $\log 2$ must have limiting norm zero at that $k$: the ratio of the two pairings on nonzero columns is $1/2$ on one subsequence and $2^{-(1+1/k)}$ on the other. There can be no vanishing ordered correction to the given columns. In (8) each selected singleton is absent in at least one extraction. Its budget would have to cover its entire table weight. This is why finite time resolution cannot simply replace (4).

Conversely, the test is sufficient only. Even a perfectly stable vacuum column can coexist with wildly different transitions from excited spectator sectors. For example use the same truncated ladder as in §5, leave the ground copy unaltered and double the squared amplitude on half the other copies. The original ground curve is exact. But $C_f$ for a filter selecting energy one now has a positive limit, while $\gamma$ diverges. The finite-table test cannot keep that atom at bounded cost.

Finally a sequence of unit columns with energies tending to infinity has all strictly positive fixed-time limits zero but time-zero norm one. In §4 such mass is included in (5). A claim covering all roundings at zero needs this kind of control.

## 7. Relation to earlier criteria

The ordered norm objective, spectral correction and short translates are from [#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341). The square-root comparison uses the mixed-eigenbasis method also used in [#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253). The scalar reflected variance principle is present in the E8 work [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762), [#6436](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) and [#7244](https://github.com/OpenRSI-Foundation/physics-commons/issues/7244). The new implication couples the scaled matrix variance of energy filters to a fixed-rank table and full-sequence realization, including the regime in §5. This changes the hypotheses of the half-weight obstruction. It does not contradict it. The price is control at arbitrarily fine frequency resolution, including mixed labels and the omitted response. See [review.md](review.md) for comparisons and limitations.

## 8. Self-adjoint words and a way to cut the reverse response

Two changes to the test are allowed, with the same conclusion.

* In $K(u)$ replace the margins $g_v/2,g_v/2$ by $g_v/2+j,g_v/2-j$ and take a real symmetric average over integer $j$ with weights summing to one. The weights can be signed. Keep the margins strictly positive. The new operator is self-adjoint, with unchanged partial mean and vacuum compression. In a four-slab reading the two outside gaps change by opposite integer differences of the shifts. All still fit the same period. Use this new operator in **every** quadratic reading, including cross terms in (2). The projection proof of (3) is unchanged.
* In (5) replace the leading one in $f_{*,s}$ by a real allowed filter $h_s$ tending to one **uniformly** on $X$. To bound the total trace in §4 fix a sufficiently large $s$ so that the rounded sum of filters is at least $1/2$ everywhere on $X$ on a mesh tail. This bounds the total by twice the sum of the readings on the ground columns. The remaining proof of (8) uses the pointwise limit of $f_{*,s}$ and is unchanged.

Use both changes in §5 with the self-adjoint slab $A+A^*$ in place of the raising slab $A$. Its ground column is unchanged. Take $h=\log 2$, and shifts $j=0,N,-N$ with respective weights $17/9,-4/9,-4/9$. There is room since $g_v/2>(k-3/2)N$ for the stated filters. The two-slab operator connects levels within a copy differing by zero or two. Translation acts on a matrix entry of energy difference $\Delta$ by the factor
$$
 17/9-(8/9)\cosh((\log 2)\Delta),
$$
which is one at zero and zero at either difference of magnitude two. Thus the altered $K_f$ is diagonal. Its entries divided by $\sqrt{\rho_{im}}$ are
$$
 (1+(-1)^N\epsilon_k1_{i=0})
 \left[ f_N(1)1_{m<N}/4+4 f_N(-1)1_{m>0} \right].
$$

Choose both $f_{1,s}$ and $h_s$ to vanish at $-1$ while retaining their approximations on $X$. The set in the $x$ coordinate is now $[0,1]\cup\{e\}$. The same density proof works there by rescaling the compact interval, including the constant function in the span. Approximate first, then subtract the residual value at $-1$ as a constant. For fixed $s$, rounding leaves $f_N(-1)=O_s(1/N)$ for both tests and their difference. Its contribution to the standard deviation is $O_s(1/N)$, still vanishing after multiplication by $\sqrt\gamma=O_k(\sqrt N)$. The bounds in §5 follow unchanged.

The two adjustments have different jobs. With symmetric margins alone the off-diagonal path through level $m+1$ between $m$ and $m+2$ carries the filter value at zero. In fact its matrix entry is
$(\rho_{im}\rho_{i,m+2})^{1/4}(1+(-1)^N\epsilon_k1_{i=0})f(0)$.
For the omitted test $f(0)\to1$, so just the $m=0$ entries give a squared norm bounded away from zero at fixed $k$. With the shifts but an unchanged sum filter one, the diagonal response of that sum has a nonvanishing variance at fixed $k$ from the reverse transition. If the two component variances both vanished, the sum variance would vanish by the triangle inequality. Thus these failures cannot be cured by a more accurate evaluation of the same unmodified tests.

## 9. A limitation even with many periods

**Theorem 4.** Fix **in advance** any finite integer cutoff $J_{Nk}\ge M$ at each lattice, with no bound on how fast it grows. There are two sequences with the same finite-dimensional positive transfer at each lattice and a bounded self-adjoint mark in each sequence. They have equal unmarked traces at **all** periods and equal marked periodic traces through $J_{Nk}$ steps, exactly, with any number of insertions of the respective mark and any allocation of empty steps. The ordered vacuum probability at $M$ tends to $1/2$, and every positive thermal power sum is uniformly bounded. One sequence already has the required inner and outer limits for its centered column. In the other:

1. For arbitrary representatives having actual inner norm and time-pairing limits, the least possible fixed-$k$ mesh limsup of the **squared** norm correction is $1/8$.
2. With the additional requirement of matching the outer target, the least ordered upper squared cost is $(2-\sqrt2)/4$.
3. With only the original column and its translates, matching the target with actual inner limits is impossible.

In particular even the availability of arbitrarily many preassigned periods, unbounded in the limit, cannot by itself give the ordered **closeness** assertion for this class. The dimension can grow with the cutoff. This statement does not cover adaptive stopping based on the unknown examples or a specified dimension bound.

**Matching the traces.** Keep $a,M,b,k$ from §5. Write $J=J_{Nk}$, $D=J+1$, $\xi=\exp(-(D+M+N)^2)$. Choose a list $X_+$ of $D$ distinct numbers consisting of one and $D-1$ numbers in $(0,\xi)$. Let $P$ be the monic polynomial with these roots. For a sufficiently small positive constant $\eta$, the roots $X_-$ of $P+\eta$ are again distinct, real and positive, one in $(1-\xi,1)$ and all others in $(0,\xi)$. This follows by persistence of simple real roots and $P'(1)>0$ (or sign changes in disjoint intervals). Newton's identities give
$$
 \sum_{x\in X_+} x^j=\sum_{x\in X_-}x^j,\qquad 0\le j\le J .
$$
Only the constant coefficient changed, and the lists have equal length.

Over each number $x$ place a three-level copy with transfer
$$
 x\,\operatorname{diag}(1,e^{-a\lambda_1},e^{-a\lambda_2}),
 \qquad \lambda_1=1,\quad\lambda_2=1+1/k .
$$
Take their direct sum. In a copy of type $i$ the mark is
$A_i=e^{b\lambda_i}(|i\rangle\langle0|+|0\rangle\langle i|)/2$,
$i=1,2$, of width zero. A single mark is the direct sum over copies. In the stable sequence assign type one to $X_+$ and type two to $X_-$. In the alternating sequence do this on even meshes and swap the assignment on odd meshes. Both the transfer spectrum and the mark spectrum separately agree at every lattice. Equivalently, by permuting whole copies, one can fix the mark and change the transfer by conjugation.

Within each copy every word of total time $j$ contributes $x^j$ times its type-dependent visible trace. Hence all the stated traces agree. For each fixed repetition of $M$ eventually within the cutoff, the normalized readings at fixed physical gaps have inner limits whenever the gaps converge: they are ratios of sums of the two visible traces. The same holds directly at $M$. The unmarked transfer is identical before the optional permutation. The vacuum is simple. At fixed $k$, the two large roots have $M$th powers tending to one and the remaining $M$th powers sum to at most $2D\xi^M$. Thus
$$
 \lim_N p_0=\frac1{2(1+4^{-k}+4^{-k-1})}.
$$
For any fixed $\beta>0$, bounding the tiny terms by $2D\xi^{M\beta}$ also proves the uniform power-sum assertion. Both normalized and unnormalized equalities of the marked measurements are exact on the specified range. This includes the four-slab readings. Their agreement supplies no assurance that the fluctuation test passes.

**Computing the cost.** Denote the two excited vectors in the unique $x=1$ copy by $v_1,v_2$. At the ground source, $T^l A\Omega=v_i/2$ for the assigned type. In the stable sequence the target at any time $t$ is $e^{-t}/4$. In the alternating sequence take any proposed columns $y_N$ at fixed $k$ with inner limits for all the pairings. Write $s=\lim_N\|y_N\|^2$. Their spectral measures on the compact energy interval have a common weak limit. Indeed one may use $t=0,\log 2,2\log 2,\ldots$ at exactly $0,N,2N,\ldots$ steps. These are all polynomial moments in the coordinate $2^{-E}$, which determine a finite measure on $[0,1]$ by uniform approximation.

Choose disjoint small intervals about $\lambda_1,\lambda_2$ with endpoints of zero limiting mass. Let the limiting masses in them be $a_1^2,a_2^2$, so $a_1^2+a_2^2\le s$. The parity-$i$ inner product with $v_i$ has absolute limsup at most $a_i$. Therefore
$$
 \limsup_N\|y_N-T^l A\Omega\|^2
 \ge s+1/4-\min(a_1,a_2)
 \ge s+1/4-\sqrt{s/2}
 =(\sqrt s-1/(2\sqrt2))^2+1/8 .                                 \tag{10}
$$
This also allows other levels very close to either energy. Equality in the minimum is attained by $(v_1+v_2)/4$. For outer matching one must have $s\to1/4$ as $k$ grows, giving the stated second constant. It is attained by $(v_1+v_2)/(2\sqrt2)$, whose time curve tends to $e^{-t}/4$. Finally all translates of the prescribed ground column are collinear with it at each lattice. Inner convergence then forces zero limiting norm by the two distinct time ratios in §6.

This strengthens the range of indistinguishable observations relative to the single-period examples of [#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341) and [#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253). It addresses the extra norm-closeness objective and the translate restriction. Arbitrary representatives without that closeness do exist here. The construction is an abstract transfer obstruction, with no claim that these data occur in Wilson gauge theory.
