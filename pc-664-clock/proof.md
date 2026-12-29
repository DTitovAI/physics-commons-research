# A positive-density exclusion clock for diagonal ETH: thermal edges and nonthermal interiors at the same bulk energies

Denis Titov

## 1. Scope and theorem

This is a **partial result** for [Physics Commons PC-664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-664). We change the interaction of [#12146](https://github.com/OpenRSI-Foundation/physics-commons/issues/12146). The new mobile particles have a genuine positive limiting density and an extensive kinetic energy. The tape still has **one logical pointer, two delimiters and a minimal defect count**. Strong diagonal ETH below holds at the two energy edges **conditional on the charge density**. These edges can be strictly inside the spectrum of the Hamiltonian. At the same bulk energies other sectors violate the requested conclusion. The model cannot serve as an all-sector example.

Consider periodic chains of length $L$ with a fixed interaction defined in §2, site dimension $74$. Four diagonal additive charges select one delimiter of each kind, one pointer and one defect as specified there. A fifth charge is
$$Q=N+K,$$
where $N$ counts outer tape ones and $K$ counts exclusion particles. In Theorem 1 only the sum is fixed. Neither summand, momentum, a history, a boundary twist nor the energy is a further resolved number. All momenta are pooled.

Write $q=\lim Q/L$, $0<q<2$, and define
$$
 I_q=[\max(0,q-1),\min(1,q)],\qquad f(r)=2\sin(\pi r)/\pi.
$$
Use the signs $-$ and $+$ for lower and upper, respectively. Let
$$
 r_-=\mathrm{proj}_{I_q}(2/3),\quad r_+=\mathrm{proj}_{I_q}(1/3),\quad
 e_\pm(q)=q-r_\pm\pm f(r_\pm).
\tag{1}
$$

**Theorem 1.** The intensive spectral edges on the unrestricted tensor product tend to $-2/\pi$ and $1+2/\pi$. For the four counts above and any feasible sequence $Q/L\to q$ the limiting energy-density interval is $[e_-(q),e_+(q)]$.

1. If $E/L\to e_\pm(q)$, the reduced state of **every** unit energy eigenvector in the sector, on any interval of fixed length $m$, tends in trace norm to
$$
 \tau_{q-r_\pm}^{\otimes m}\otimes \Gamma_{\pm,r_\pm}^{(m)},\qquad
 \tau_p=\sum_{i,j=0}^1 \frac{\Pr(\mathrm{Bernoulli}(p)=i)}{2}
     |D_{ij}\rangle\langle D_{ij}|.
\tag{2}
$$
Here $\Gamma$ is the local particle state of the filled arc in §6. The convergence is uniform over positions and over every shrinking shell at this density, including all superpositions in any one exact eigenspace. Thus the same limit holds for the shell trace whenever nonempty. There is no requirement on a minimum width. The [quantitative estimate](rate.md) is $O_{m,q}(L^{-1}+\sqrt{\delta+|Q/L-q|})$ in a density window of half-width $\delta$. The exponent on the width is sharp.
2. At each strict intermediate $e$, there are admissible shells with two sequences of exact eigenvectors distinguished by a fixed local particle current. This is a failure of the universal shell assertion there. We do not claim failure for every choice of a very narrow window.
3. Every point of the closed conditional interval admits shells of rank at least $2^n$, $n=L-3$, for all sufficiently large $L$, with $Q=qL+O(1)$ and bounded width in **total** energy. Every strict bulk energy of the full chain occurs both in part 1 and in part 2 for different $q$. At either edge $0<r_\pm<1$. For example at $q=1$ the limiting fillings are $2/3$ and $1/3$, and the two densities are $1/3-\sqrt{3}/\pi$ and $2/3+\sqrt{3}/\pi$.

A second result, [the exact obstruction for the tape](resonance.md), fixes $N$ and $K$ separately. For observables of this subsystem the uniform estimate holds through the interior unless a zero Fourier sum intervenes. In that case coherent eigenvectors at a single energy can retain a macroscopically atypical tape. This distinction is relevant even when every individual wave in a natural eigenbasis passes the local test.

## 2. Local rule on the full spin space

The old tape is specified by the finite tables in [model.py](model.py), copied from the [pinned model](https://github.com/DTitovAI/physics-commons-research/blob/2718b97aa60b6c3a53fb394be7e43b95e2bc32d9/pc-664-registers/model.py). The proofs we use from that version are [§§2–6](https://github.com/DTitovAI/physics-commons-research/blob/2718b97aa60b6c3a53fb394be7e43b95e2bc32d9/pc-664-registers/proof.md) and [the independent word count](https://github.com/DTitovAI/physics-commons-research/blob/2718b97aa60b6c3a53fb394be7e43b95e2bc32d9/pc-664-registers/sector.md). No ETH conclusion for the new model is taken from them.

Each site has one tape letter and an occupation $\eta_i=0,1$. Enlarge the 35 letters by $a^*,b^*$. Erase stars for the old counts $N_S,N_E,N_H$ (delimiters S and E, and pointers), $W$ (incompatible ordered bonds) and $N$ (letters in the set named 'one'). For each $c=a,b$ replace the old crossing by two steps
$$
 c\,E\,S\ \longrightarrow\ c^*\,E\,S\ \longrightarrow\ E\,S\,k0 .
$$
Both exponents are zero. A star must be followed by E S. Use the old guard, preservation of the number of incompatible bonds including both outer contacts, on the erased letters. Other rules use unstarred tokens. In all rules the exponent $p$ multiplies the step by $z^p$, with the old constant
$$
 z=\exp(2\pi i\theta),\qquad
 \theta=\sum_{j\ge0}(s(j)\bmod 2)\,2^{-j-1},
$$
where $s$ is binary digit sum. Define the scheduled bond $d$ of a pointer at $h$ to have index $h$ for an ordinary pointer and $h+1$ for a starred one. Bond $i$ goes from $i$ to $i+1$. In the expanded rules the displacement of $d$ is $-1,0$ or $+1$.

At a pointer, find the unique incoming guarded tape step by matching the output there, prior to imposing any particle conditions. Write $d'$ for its input bond and $d$ for the present bond. The additional check is

| $d-d'$ | allowed |
|---|---|
| 0 | always |
| $+1$ | $\eta_d=1$ |
| $-1$ | $\eta_{d'}=0$ |

Use the signed displacement in the local rule. Let $B$ count pointers failing the star requirement, uniqueness of the incoming step, or this check, counting at most once per pointer. This is local. Set $D=W+B$. The four charges are
$$N_S=N_E=N_H=D=1.$$
With one S and one E, $W\ge1$ since no legal edge leaves E. At $W=1$ the only bad bond is E S since no legal edge enters S. Thus the charge condition gives exactly $W=1,B=0$ without pinning a bond. There is no constraint on which particles can move.

Here is a full-space prescription including off-sector choices. For a right hop $10\to01$ across $i$ propose the tape step with input bond $i$ if a pointer is scheduled there, otherwise the identity. For a left hop $01\to10$ propose the inverse tape step with predecessor bond $i$ if present, otherwise the identity. More explicitly, on the reverse side test the incoming step at all pointers whose current scheduled bond is within one of $i$ and select those whose incoming bond equals $i$. Reject ambiguous or undefined required matches on either side. Keep a right move only when the reverse proposal recovers its input and uses the inverse update (identity paired with identity), and when $N_S,N_E,N_H,D,N$ are unchanged. These decisions use a fixed neighbourhood. A rule has length at most three plus two contacts, candidate pointers are within two of $i$, and only the checks whose supports meet the changed sites have to be compared. Radius 20 about $i$ more than suffices. Use the oriented phase above for an update and 1 for identity.

Sum the right matrix units with these amplitudes over all bonds to obtain $R$. With a fixed phase $\beta$ specified in §4 the Hamiltonian is
$$
 H=N-e^{i\beta}R-e^{-i\beta}R^\dagger .
\tag{3}
$$
This defines one deterministic translation-invariant finite-range interaction for all sufficiently large rings. It conserves the four counts, $N$ and $K$ on the full space. For fixed occupations each directed move is a partial isometry of norm at most one by the reverse test. The four-count sector is analysed next. Small graph checks below concern the restricted rules and do not invoke an extension of radius-20 patches to short rings.

## 3. Completeness and the rank coordinate

Fix $N=w$, $K=k$ temporarily. The old tape at this $w$ consists of a single directed cycle on labelled sites by the pinned count and successor proof. Erasing a star recovers precisely the input of a crossing, and conversely every crossing input has one extra copy. Before the particle check this gives **one** expanded cycle $x_t$, $0\le t<M$. The flux exponent $P(M)$ is unchanged, with $P(t)$ the cumulative exponent before step $t$. We have uniformly
$$
 M=L\binom nw [2(n+1)2^n+O(2^n+n^2)]+L .
$$
Indeed each tour has just one crossing, after the last outer word. Start the cycle at the entry with S at the chosen origin, inner word zero, and the least integer outer word of weight $w$.

Lift $d_t$ to integers in this order. Its increase over a cycle is $L(L-1)$. Between delimiter shifts it stays on the unwrapped arc starting just after S and ending just before E, with one extra position at E for the star. A tour starts at S plus one and ends at the old S reached in the forward direction. Its displacement is $L-1$, and there are $L$ tours. This argument includes $w=0,n$.

Denote the particle check at time $t$ by $a_t(\eta)\in\{0,1\}$. Put $b_t=1_{\{d_t-d_{t-1}\le0\}}$. For a cut across bond 0 define $F_\eta(0)=0$, $F_\eta(j)-F_\eta(j-1)=\eta_{j\bmod L}$ for all integers. Then
$$
 a_t=b_t+F_\eta(d_t)-F_\eta(d_{t-1}),\qquad
 r_\eta(t)=\sum_{s=1}^t b_s+F_\eta(d_t).
\tag{4}
$$
Thus $r_\eta$ increases by one at each allowed time and by zero otherwise. Its increment over a cycle is
$$
 u=\sum_{s=1}^M b_s+(L-1)k.
$$
All fibres have this same size and the ranks on each fibre run exactly once through the residues modulo $u$. In fact $u\ge nL2^n\binom nw$ by counting the left steps on the main G scans, so $M/u=O(1)$.

For a particle hop from $\eta$ to $\eta'$ across $i$, the only tape times that can change admissibility have $d_t=i$ or $d_{t-1}=i$. If both hold the time is always allowed. If only the first holds the time is allowed before and forbidden after. If only the second holds the reverse is true. These assertions follow by inserting 10 and 01 in the table. Hence
$$
 (\eta,t)\longmapsto(\eta',t+1_{\{d_t=i\}})
\tag{5}
$$
is a bijection between the two allowed fibres, with inverse exactly the left proposal. All sector moves therefore survive the full-space checks. Moreover
$$
 F_{\eta'}(j)-F_\eta(j)=1_{\{i=0\}}-1_{\{j\bmod L=i\}} .
$$
Using that $t+1$ is allowed after an update, (4) gives a rank increment $1_{\{i=0\}}$ for (5), with time unwrapped. The particle seam is the only place at which the rank changes.

## 4. Exact spectrum and degeneracies

For each root $\lambda^u=z^{P(M)}$ set
$$
 v_\lambda(\eta)=u^{-1/2}\sum_{t:a_t(\eta)=1}
          z^{P(t)}\lambda^{-r_\eta(t)}|x_t\rangle .
\tag{6}
$$
The coefficients are periodic on the lift. Fourier orthogonality in the ranks gives an orthonormal basis for every $\eta$. In the basis $|\eta\rangle v_\lambda(\eta)$, (5) makes $R$ the oriented exclusion hop, with factor $\lambda$ across bond 0. Each $\lambda$ gives a copy of the full $k$-particle clock space. This is a diagonalization, not a sector restriction.

Order the sites $1,\ldots,L$ with $L$ representing 0. In the exterior power the wrap of one particle passes the other $k-1$ particles. Compensate that sign by using the one-body right shift with seam factor $(-1)^{k-1}\lambda$. Its waves have coefficients $L^{-1/2}\exp(-ip_j x)$ with
$$
 p_j=(\arg\lambda+(k-1)\pi+2\pi j)/L,\qquad 0\le j<L .
$$
The sum of the one-body shifts acting on the occupied coordinates has the required matrix elements, since repeated sites give zero. Thus $R$ is normal within this sector. Slater determinants with $|J|=k$ give its eigenvalues and the energies
$$
 Z=\sum_{j\in J}e^{ip_j},\qquad E=w-2\operatorname{Re}(e^{i\beta} Z).
\tag{7}
$$
The empty and full clocks have $Z=0$.

**One coupling for all sizes.** Choose $\beta$ so that at a fixed $L,Q$ equality of energies implies equality of $(w,Z)$. This can be done deterministically. For each pair with different $w$ the difference in (7) as a function of $\beta$ has nonzero constant term. At equal $w$, $k$ is equal too and all the $Z$ have the same prefactor $z^{P(M)/(uL)}$ times sums of roots of unity, using a common branch and enumerating the $u$ roots. Exact equality of the remaining factors is decidable by polynomial reduction modulo a cyclotomic polynomial. Discard only the identically zero functions.

For precision, start with the closed interval $[0,1]$ in radians. Process sizes in increasing order, all feasible particles, words and roots at that size in integer order. At size $L$ take the first closed dyadic subinterval in the previous interior of length at most $2^{-L}$ certified to avoid zero for all retained differences at that size. Use increasing common denominator $2^b$, left-to-right order, and increasing $b$ starting at $L$. Test each function at the midpoint with absolute error at most $2^{-b}$, requiring the approximate modulus to exceed $2^{-b}+4L\,2^{-b}$. The derivative bound is $4L$. For definiteness truncate the computable series for the phases and Taylor expansions with interval remainder until radius below $2^{-b-2}$, rounding the midpoint to nearest multiple of $2^{-b-1}$ in the approximation. There are finitely many excluded points per size, so this terminates and defines a single computable angle by nesting. The prescription is expensive. No size-dependent tuning of the interaction or quantitative level-spacing estimate is used. Equivalently all but countably many angles work.

**Two possible twists.** At a nonzero $Z$, only $\lambda$ and possibly $-\lambda$ can contribute to one energy. Indeed, writing $\zeta=\exp(2\pi i/L)$, equality of two sums gives a ratio of nonzero sums of $\zeta^j$ whose $L$th power is $\lambda'/\lambda$ or its inverse. This ratio is a root of unity in $\mathbb Q(\zeta)$. If it has order $b$, adjoining it gives the cyclotomic field of order $\mathrm{lcm}(b,L)$ without changing the degree. Euler's totient is unchanged only if the order stays $L$ or doubles an odd $L$, by its prime factor formula. The $L$th power is therefore $\pm1$. This exception is real. For $L=9,w=1,k=3$ we get even $u=38976$. For $x=\exp(\pi i/9)$,
$$
 x(1+x^2+x^6)=1+x^4+x^6=x^3+x^4\ne0 .
$$
Both sums reduce to the displayed remainder modulo $x^6-x^3+1$. The extra factor $x$ accounts for opposite twists. We treat coherent superpositions of these sectors below.

## 5. Estimate uniform in the particle positions

Let $A$ be a tape contraction on an interval $B_0$ of length $m$. For fixed $\eta$ and any root we claim
$$
 \langle v_\lambda(\eta)|A|v_\lambda(\eta)\rangle
 = \operatorname{Tr}(A\tau_{w/n}^{\otimes m})+O_m(L^{-1}).
\tag{8}
$$
We give the details since the clock changes which tape times are present.

The number of words outside the F and G scans is $O(M/L)$ by §3. The number of words with a delimiter or pointer within any fixed enlargement of $B_0$ is $O_m(M/L)$ by translation invariance of the **unfiltered** list. We may discard such rows and columns in a matrix element between any two flat-modulus fibre vectors at cost $O_m(1/L)$, since each row and each column has at most $37^m$ possible entries and $M/u$ is bounded. On remaining main scans, admissibility at fixed pointer, orientation and delimiter locations is independent of the two data words. The incoming move along F is a right step except at entry, and along G a left step except at the turn, with both exceptions stationary. Consequently the diagonal marginal samples $m$ outer bits without replacement from weight $w$, and $m$ independent fair inner bits. Coupling with sampling with replacement gives (8) for diagonal entries, uniformly in $w$.

For off-diagonal entries write $x,y$ for the two integers, low bit first. At an entry with fixed origin, before the main scans, the number of nonpositive steps on the way from $(x,0)$ to $(x,y)$ is
$$
 (n+5)y-s(y).
$$
Indeed a nonoverflow tick with $\ell$ low ones has $n+\ell$ left moves, $n+\ell$ right moves and four stationary turns. Sum $\ell$ over the ticks to get $y-s(y)$. The lifted pointer returns to the same position. The exponent increase is
$$
 \sum_{j<y}s(j)+\sum_{a=0}^{n-1}x_a\lfloor y/2^{a+1}\rfloor .
$$
Extending to the same scan position adds a fixed count of steps and the digit sum scanned on F. These identities include $y=0$. Lift each common origin within the corresponding tour, using periodicity of (6).

For a change in positions $i,\ldots,i+m-1$ of both words set $h=n-i-m$ and $y=2^{i+m}H+v$, $y'=2^{i+m}H+v'$. With all other bits fixed, the difference of (4) is independent of $H$. The high digits cancel in the digit-sum difference, and the lift of the pointer at the scan position is independent of $H$. The exponent difference is
$$
 c+d\,s(H)+aH,\qquad d=y'-y=2^i d_0,\quad
 a=\sum_{\ell=i}^{i+m-1}(x'_\ell-x_\ell)2^{i+m-1-\ell}.
$$
The high part of every integer between $y$ and $y'$ is the same. This gives the digit-sum term. Only the changed outer bits give a surviving high part in the floor differences. At least one of $a,d$ is nonzero and $|a|,|d_0|<2^m$.

For clarity, the binary sequence defining $\theta$ admits no stretch of $8b$ consecutive equalities of a digit and its shift by $b\ge1$. For even $b$ restrict to even positions and halve the problem. For odd $b$ the interval contains positions $4j+1,4j+2$ with equal digits, whereas the shifted pair starts at an even position and has opposite digits. By compactness of digit strings, no limit of shifts can represent a rational, since both expansions at a dyadic breakpoint are eventually periodic as well. Thus for fixed $m$ and $0<|d_0|<2^m$, $\operatorname{dist}(2^i d_0\theta,\mathbb Z)$ is bounded below uniformly in $i$.

Averaging the phases over all $H$ gives in modulus
$$
 \prod_{j=0}^{h-1}|\cos(\pi\theta(d+a2^j))|\le C_m\gamma_m^h,\qquad \gamma_m<1 .
$$
For $d=0$ use the geometric sum with ratio $z^a$. Otherwise twice one angle in turns minus the next is $\theta d$, so in each pair one angle stays a fixed distance from an integer. For each fixed relative pointer position, there is at most one translation for each possible starting digit $i$ of the physical block. Summing the geometric bound over those translations costs $O_m(1)$ instead of $L$, even with arbitrary admissibility weights zero or one. This proves (8).

**Opposite twists.** On the allowed times of a fixed $\eta$ let $U_\eta$ advance to the next allowed time, multiplying by the product of the intervening tape phases. It acts on (6) by $\lambda$. For a compressed tape matrix $A$ we have
$$
 |1-\bar\lambda\lambda'|\,
 |\langle v_\lambda|A|v_{\lambda'}\rangle|
 \le C_m/L .
\tag{9}
$$
To see this, split the full tape cycle into arcs starting at each allowed time and ending at the next, counting the outgoing steps of each arc exactly once. Mark an arc if any of those steps has its pointer near $B_0$, including the fixed halo needed for every move, reverse guard and admissibility test. There are $O_m(M/L)$ marked arcs by translation counting, even if some arcs are long. In an unmarked row, the compressed matrices $U_\eta^\dagger A U_\eta$ and $A$ coincide. Indeed any legal word agreeing off $B_0$ follows exactly the same moves outside the block until the next allowed time, with identical phases and tests. Conversely any such agreement at the end can be transported backwards through these same steps. The two words retain equal counts along the replacements, and all checks outside the unchanged block are identical. This proves equality of the rows, including the absence of a matrix entry on one side iff absent on the other. Each remaining row has at most twice the local row bound. Using the flat moduli in (6) proves (9). For opposite roots the prefactor is two.

**Local changes of clock configuration.** Put the cut outside $B_0$. If $\eta,\eta'$ agree outside and have equal total particle number, one can pass between them by at most $m^2$ adjacent swaps inside. For all tape words except $O_m(M/L)$ with pointer near this interval, (5) and its inverse leave the tape, phases and rank unchanged. Thus replacing the bra occupation by $\eta'$ in (8) or (9) costs only $O_m(1/L)$ in the matrix element by the same row and column count. In (9) this assertion concerns the matrix element itself for opposite roots.

Expand an eigenvector at nonzero $Z$ as a sum of lifted clock vectors $\chi_\lambda$ using (6). There are at most two and $\sum_\lambda\|\chi_\lambda\|^2=1$. For each fixed local matrix unit on the clock, the sum over exterior occupations of the absolute products of coefficients is at most one by Cauchy–Schwarz. Applying the preceding estimates gives
$$
 \left\|\rho_{B_0}-
 \tau_{w/n}^{\otimes m}\otimes
 \sum_\lambda \operatorname{Tr}_{B_0^c}|\chi_\lambda\rangle\langle\chi_\lambda|
 \right\|_1\le C_m/L .
\tag{10}
$$
The trace on the right is on clock sites in the cut convention above. Particle-number-changing matrix units have zero expectation since $k$ is sharp. Finite local dimension allows passage from entry bounds to trace norm. No simplicity inside a fixed $\lambda$ space has been assumed.

## 6. The two conditional edges

For a fixed filling $r=k/L$, any arc of $k$ consecutive modes has sum of modulus $\sin(\pi r)/\sin(\pi/L)$. The maximum real projection of a set of $k$ modes is obtained by taking the $k$ largest cosines, hence by such an arc. The full spectral bound follows even outside the four-count sector. At fixed $K=k$ decompose a unit vector into tape components at each $\eta$. Bounding each directed matrix element by the product of their norms bounds the absolute hopping expectation by the largest eigenvalue of the ordinary exclusion adjacency matrix with positive weights. Its top eigenvalue is $2\sin(\pi r)/\sin(\pi/L)$, by the same exterior-power computation with seam factor 1, including the parity sign. Together with $0\le N\le L$ this gives the claimed outer bounds. They are attained in the limit by taking $k/L\to1/2$ and $w=0$ or $n$ with suitable arcs in (7).

At fixed $Q/L\to q$, any subsequential limit $r$ belongs to $I_q$, and (7) gives
$$
 q-r-f(r)\le e\le q-r+f(r).
\tag{11}
$$
The lower function is strictly convex and the upper strictly concave on the interior of the unit interval. Their unique optimizers on $I_q$ are exactly (1). Therefore every sequence at either edge has $k/L\to r_\pm$, $w/n\to q-r_\pm$. Since $f(r_\pm)>0$, the complex sum is nonzero for all sufficiently large lengths and (10) applies.

In a normalized clock component the limiting occupation of modes is the filled arc of length $2\pi r_\pm$ centered at $-\beta$ on the lower edge and $\pi-\beta$ on the upper edge. We justify this also for arbitrary coherent vectors. The one-particle matrix in the mode basis is diagonal since the component has a sharp complex $Z$ and moving a particle between distinct modes changes it. Write $n_j$ for its diagonal, $0\le n_j\le1$, $\sum n_j=k$. Take the $k$ modes $F$ with largest cosine relative to the designated center. The projection deficit from these is $o(L)$ by (11) and the limit of the best arc. Subtracting a cutoff between the last included and first excluded cosines gives
$$
 \sum_j |\cos(p_j-\mathrm{center})-\mathrm{cutoff}|
             |n_j-1_{j\in F}|=o(L).
$$
The cutoff tends to $\cos(\pi r_\pm)$ strictly between $-1$ and $1$. The fraction of modes within a distance $\epsilon$ of that cutoff is $O_{r_\pm}(\epsilon)+o(1)$. Taking limits in that order proves $\sum_j |n_j-1_{j\in F}|=o(L)$. This sum also bounds departure from the sea in any fixed interval as follows.

A local spin matrix unit preserving particle number can be expressed as a finite polynomial in the fermion fields on that interval. The parity strings to the left cancel with the cut outside it. In these polynomials split each field into particle and hole parts relative to $F$. A particle annihilator on the complement or a hole annihilator on $F$, with the coefficients of a single site, acting on our component has squared norm at most
$$
 L^{-1}\sum_j|n_j-1_{j\in F}|=o(1)
$$
by diagonality. Every split field has norm at most one. Normal order by the anticommutation relations. Scalar terms equal the sea expectation. Every other term has such an annihilator at the right or its adjoint at the left and contributes $o(1)$. This argument does not assume that the clock component is Gaussian. For the sea itself the local correlations are determinants of its one-body matrix, by multilinearity of the exterior product. Its entries $\langle c_x^\dagger c_y\rangle$ tend to
$$
 \frac1{2\pi}\int_{\mathrm{arc}}e^{ip(x-y)}\,dp .
$$
These number-conserving determinant expectations specify $\Gamma_{\pm,r_\pm}^{(m)}$ in (2), with the same local parity convention. The mesh offset from the twist is immaterial. Combining with (10) proves (2). Uniformity follows by taking a violating subsequence if the supremum failed, and translating the cut as needed. An energy-shell trace in this sector is a convex combination of the reductions just bounded, proving the claimed comparison with the microcanonical expectation.

## 7. Realization, entropy and failure in the interior

The union of the intervals in (11) is the range of the continuous function
$$
 (r,c)\longmapsto q-r-f(r)c,\quad (r,c)\in I_q\times[-1,1].
$$
Each strict intermediate value is obtained with $r$ in the interior of $I_q$ and $-1<c<1$, since the image of this open rectangle is an open interval with the same closure. Choose $Q$ within a bounded distance of $qL$ and round $k$ to the feasible interval $[\max(0,Q-n),\min(L,Q)]$ near $rL$. For $Q=qL+O(1)$ this changes $k$ by $O(1)$, including at the endpoints. For every $\lambda$ choose a consecutive arc of $k$ modes with center within $\pi/L$ of $-\beta+\arccos c$. Formula (7) gives $E=eL+O(1)$ uniformly in $\lambda$. The $u$ orthogonal lifts give at least $2^n$ states in a single bounded-total-width window. The same construction with $o(L)$ rounding errors gives convergence for any feasible $Q/L\to q$.

For $|c|<1$ choose also the center $-\beta-\arccos c$. Let $R_i$ denote the local right move on a fixed bond, including its tape update. For either lifted Slater wave,
$$
 \langle R_i\rangle=Z/L,\qquad
 \langle -i(e^{i\beta}R_i-e^{-i\beta}R_i^\dagger)\rangle
 \longrightarrow \pm f(r)\sqrt{1-c^2}.
\tag{12}
$$
Indeed the elementary hop is exactly the clock hop in the fibre basis, so a plane wave contributes its eigenvalue divided by $L$ at each bond, including the seam. The two states cannot both agree with the same shell trace. The difference is witnessed by a bounded observable of fixed range. This proves the stated failure without any restriction to nondegenerate levels.

The lower curve from $q=1/2$ to $q=2$ covers $[-2/\pi,1)$, and the upper curve from $q=0$ to $q=3/2$ covers $(0,1+2/\pi]$ (limiting endpoints at $q=0,2$ omitted). Conversely, for any strict bulk $e$, choose $r=1/2$ and $p\in(0,1)$ with $|e-p|<2/\pi$. Taking $q=p+1/2$ gives the interior witness above. Thus the energy density alone never decides the test in this model. At $q=1$, for instance, a shell about $e=1/2$ can have limiting currents $\pm2/\pi$ at that same charge. This completes Theorem 1.

## Appendix. Independent cancellation check at the exceptional pair

There is a second proof of the part of (9) used in (10). For $\lambda'=-\lambda$ the same-rank calculation for (8) acquires the factor $(-1)^{r_\eta(t')}$ on one of the two words. Include the diagonal data pairs in this calculation. For $h\ge1$ the high part $2^{i+m}H$ is even, so the nonpositive-step formula in §5 shows that the new factor is a constant sign times $(-1)^{s(H)}$. The high-bit sum now has modulus
$$
 \prod_{j=0}^{h-1}\left|\cos\left(\pi[\theta(d+a2^j)+1/2]\right)\right|.
$$
Twice an argument in turns minus the next is $\theta d+1/2$. Its distance to the integers is $1/2$ if $d=0$, and otherwise at least $\operatorname{dist}(2\theta d,\mathbb Z)/2$, bounded below by the same binary lemma. Thus this product decays geometrically even on diagonal pairs. As before the rotation sum costs only a constant. The case $h=0$ costs one orientation. This proves the needed opposite-twist estimate without the arc comparison.
