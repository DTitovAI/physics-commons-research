# Failure of universal weak eigenstate thermalization in thin bosonic shells

Denis Titov · Independent researcher · [PC-15141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15141)

## 1. Statement and quantifiers

Let $H_S,X$ be finite Hermitian matrices, $\lambda$ real and nonzero, and

$$
 H_M=H_S+B_M+\lambda X\phi_M,\qquad
 B_M=\sum_{k=1}^{M}\omega_k a_k^\dagger a_k,\qquad
 \phi_M=\sum_{k=1}^{M}(g_k a_k^\dagger+\overline g_k a_k).
$$

Tensor identities are implicit. Write $E_0(M)=\inf\operatorname{spec} H_M$. Let $J\ge0$ be any of the finite spectral densities in the question, with $C=\int_0^\infty J(u)/u\,du<\infty$. Take the window

$$
 I_M=[E_0(M)+eM-w_M,E_0(M)+eM+w_M].
$$

The universal reading of the question permits every subextensive width, in particular $2w_M=2/M$. The distinction between this and a positive lower bound on width is essential.

**Theorem.** Suppose $[H_S,X]\ne0$. For every $e>0$ and every prescribed sequence $w_M>0$ tending to zero there is a discretization obeying all the stated measure assumptions, a fixed symmetry sector as specified below and a fixed Hermitian system observable $A$, $\|A\|=1$, for which

$$
 \liminf_{M\to\infty}
 \frac{1}{D_M}\sum_{\alpha\in I_M}
 \left(\langle\alpha|A|\alpha\rangle-\overline A_M\right)^2>0.
 \tag{1}
$$

Here $D_M$ is the dimension in the sector, $\overline A_M$ is its normalized shell trace and the inequality is uniform over the choice of energy eigenbasis there. The $M$ frequencies can be positive and rationally independent, with every coupling nonzero. The unweighted empirical frequency law can tend to any prescribed probability $\nu$ on a compact band $[a,b]\subset(0,\infty)$ with $a<b$, including one with a smooth density. When $J$ too is supported in this band all frequencies can be taken in the band. In fact

$$
 \frac{\log D_M}{M}\ \longrightarrow\
 \beta e-\int\log(1-\exp(-\beta u))\,d\nu(u)>0,\qquad
 e=\int\frac{u}{\exp(\beta u)-1}\,d\nu(u).
 \tag{2}
$$

Resolve system-only symmetries by decomposing the pair into irreducible blocks and choosing one copy of a noncommuting block. If an involution $S$ on this block commutes with $H_S$ and reverses $X$, work in one **prescribed** sector $\sigma=\pm1$ of $S(-1)^{\sum n_k}$. Otherwise use the block itself. Section 6 checks that further unitary product symmetries within that block can be excluded. The reference energy is always the full ground energy. There is no splitting into classes defined by an individual eigenstate or an arbitrary function of the Hamiltonian.

Consequently **no noncommuting tuple** guarantees even weak diagonal ETH for all these discretizations and widths. Indeed the squared error is bounded by 4, so a variance bounded below forces a positive fraction above a fixed absolute tolerance. Strong ETH fails on the diagonal alone. In the commuting case, after resolving simultaneous system eigenvectors (including multiplicities), each compressed system observable is scalar and has zero off-diagonal entries within the sector. This last case is trivial and relies on resolving those symmetries.

This leaves open what can be guaranteed for widths bounded below or for additional restrictions on the weights or grid. The construction below deliberately uses modes of very small nonzero weight. It does not assert failure for a specific physical quadrature.

## 2. Uniform contrast from a finite interacting subsystem

Choose successive finite oscillator sets, called cores, indexed by $j$. Their positive atomic coupling measures tend weakly to $J(u)\,du$, with reorganization sums $C_j\to C$ and uniform integrability of $1/u$ at zero. For example truncate to $[1/j,j]$ and replace mass on each interval of a partition by an interior atom, using both absolute mesh and relative mesh tending to zero. Omit zero masses, use square roots as couplings, and use arbitrarily small interior displacements. Uniform integrability follows by comparing $1/u$ within each interval and bounding the small-frequency sum by a constant times $\int_0^{2\epsilon}J(u)/u\,du$ for sufficiently fine partitions. A band-supported density admits interior nodes in the band. The empty core is allowed for $J=0$.

At finite size let $K=B+\lambda X\phi$ on the chosen block. In an $X$ eigenbasis with eigenvalues $x_p$ each $K_p$ is unitarily equivalent by displacement to $B-\lambda^2 x_p^2 C_j$. Thus $K+H_S$ is self-adjoint with compact resolvent and has trace-class Gibbs factors at every positive inverse temperature. These facts also hold on the full system. The ground is uniformly bounded in absolute value by $\|H_S\|+\lambda^2\|X\|^2 C_j$ by completion of squares and a vacuum trial state.

On the chosen block, of dimension $d$, set

$$
 F_j=H_S-\lambda^2 C_j X^2,\quad F=H_S-\lambda^2 C X^2,\quad
 T=F-d^{-1}\operatorname{tr}(F)I,\qquad A=T/\|T\|.
$$

The commutator $[F,X]=[H_S,X]\ne0$ gives $T\ne0$. Extend $A$ by zero off the block. It respects the indicated parity.

We will need **uniform** thermal contrast, even as the core size grows. For $0<t\le1$ and $Z_B(t)=\operatorname{Tr}e^{-tB}$,

$$
 Z_B(t)^{-1}\operatorname{Tr}_{B} e^{-t(K+H_S)}
   =I-t F_j+O(t^2)
 \tag{3}
$$

in matrix norm, with constants independent of the core. To see this, expand in insertions of the bounded $H_S$. The term without insertions is $\exp(t\lambda^2 C_j X^2)$. For $r\ge2$ the ordered simplex has volume $t^r/r!$. The trace norm of the integrand is at most $\|H_S\|^r\operatorname{Tr}e^{-tK}$ by Schatten Hölder with exponents $t/t_i$ for the time gaps $t_i$ (infinity for zero gaps). This gives absolute trace-norm convergence of the bounded perturbation expansion, and partial trace contracts trace norm. The ratio $\operatorname{Tr}e^{-tK}/Z_B(t)$ is bounded uniformly.

The one-insertion matrix element is
$$
 -t(H_S)_{pq}\int_0^1
 \frac{\operatorname{Tr}(e^{-(1-v)tK_p}e^{-vtK_q})}{Z_B(t)}\,dv.
$$
The ratio in the integrand is $1+O(t)$ uniformly. Hölder gives the upper bound $\exp(t\lambda^2 C_j((1-v)x_p^2+v x_q^2))$. In a displaced number state of $K_p$ of energy $L$, the expectation of $K_q$ is $L-2\lambda^2 x_p(x_q-x_p)C_j$, since the expectation of $\phi$ is $-2\lambda x_p C_j$. Scalar Jensen for its spectral measure gives a lower bound on the ratio of
$\exp(t\lambda^2 x_p^2 C_j+2vt\lambda^2 x_p(x_q-x_p)C_j)$. This proves (3), without a uniform lower cutoff on core frequencies.

The normalized thermal expectation of $A$ is therefore
$-t\,\operatorname{tr}(AF_j)/d+O(t^2)$. Its limiting slope is nonzero since $\operatorname{tr}(AF)=\operatorname{tr}(T^2)/\|T\|>0$. Choose a small fixed $t$ and compare $t$ and $t/2$. For all large $j$ the means differ by a fixed positive amount. Each is a convex combination of normalized traces on **whole** energy eigenspaces in the block, split by core parity if present. Thus select two such projectors $P_1,P_2$ with
$$
 d_i=\operatorname{rank}P_i,\qquad a_i=\operatorname{Tr}(P_i A)/d_i,\qquad
 |a_1-a_2|\ge\delta>0
 \tag{4}
$$
for a common $\delta$ (reduce the thermal gap by a factor two if necessary). Write their energies as $E_*+\Delta_i$, with $E_*$ the ground of the full core and $\Delta_i\ge0$. Write their parities as $\pi_i$ when applicable. Equal energies of opposite parities are allowed. No upper bound on $\Delta_i$ or the ranks uniform in $j$ is needed.

## 3. Placing two groups inside one window

Fix $j$ first. All constants in Sections 3–5 may depend on it. Add initially free oscillators, of two kinds.

* The large group consists of modes at frequencies $m_l h_M$ for a finite set of distinct positive odd integers $m_l$ with greatest common divisor 1. Give them proportions $p_l>0$ with $\sum p_l=1$. We can take a fine mesh of odd multiples of a small $h>0$ interior to $[a,b]$, including two consecutive odd integers. Choose the proportions to approximate $\nu$ weakly, assigning a vanishing total additional mass if necessary to make them positive. With increasing stage take $h\to0$ and the approximation error to zero.
* Two auxiliary groups, called tags, have $L_1,L_2$ identical modes respectively, fixed for this stage. Their intended total occupations are $s_1=1$ and $s_2=2$, each used alone. In the large group distribute the remaining $M-K_j-L_1-L_2$ modes in the stated proportions with bounded rounding errors, where $K_j$ is the number of core oscillators.

Take a real offset $z$ near zero. Choose integers $\ell_i$ satisfying
$$
 a<\frac{z-\Delta_i-\ell_i h}{s_i}<b,\qquad
 \pi_i(-1)^{\ell_i+s_i}=\sigma
 \tag{5}
$$
with the parity requirement dropped if absent. The permitted interval for each $\ell_i$ has length $s_i(b-a)/h>2$ for small $h$. These strict frequency conditions and the approximation of $\nu$ with a little slack persist on a nonempty open set of pairs $(h,z)$ with all the integers fixed.

Choose $(h,z)$ in that set so that for any core energy $E_*+\Delta$, any $r\in\mathbb Z$ and any two nonnegative integers $k_i$, the relation
$$
 \Delta+rh+\sum_i (k_i/s_i)(z-\Delta_i-\ell_i h)-z=0
 \tag{6}
$$
holds only when it is an identity in both variables. This excludes a countable union of lines or empty sets. The coefficient of $z$ forces $k_1+k_2/2=1$. Thus the only identities use $s_i$ quanta of just one tag group, $r=\ell_i$ and $\Delta=\Delta_i$. The total parity in (5) then selects precisely the required core projector, including in the case of coinciding energies.

For each sufficiently large $M$, take $N$ a nearest even integer to $eM/h$ and set
$$
 h_M=(eM-z)/N,\qquad
 u_{i,M}=\frac{z-\Delta_i-\ell_i h_M+\epsilon_i w_M/3}{s_i},
 \quad \epsilon_1=-1,\quad \epsilon_2=1 .
$$
Use $u_{i,M}$ as the tag frequencies. We have $h_M=h+O(M^{-1})$ and all added frequencies eventually lie inside the band. The total level $n$ in the large group is the sum of occupations weighted by their integers $m_l$, hence its parity is the number parity. The states selected above, at level $N+\ell_i$, have exact energies
$$
 E_*+eM+\epsilon_i w_M/3 .
$$
Here $E_*$ is still the full ground because the added modes are free. The two energies are separated for every $M$.

## 4. Counting the rest of the shell

Write $R_M(n)$ for the multiplicity of level $n$ of the large group alone, zero for $n<0$. Let $\theta>0$ solve
$$
 \sum_l p_l\frac{m_l}{\exp(\theta m_l)-1}=\frac{e}{h}.
$$
There is a unique solution by strict decrease from infinity to zero. For fixed integer $r$ and for arbitrary integer $r$, respectively, we have
$$
 \frac{R_M(N+r)}{R_M(N)}\longrightarrow e^{\theta r},\qquad
 \frac{R_M(N+r)}{R_M(N)}\le C_0 e^{\theta r}.
 \tag{7}
$$
All estimates here are for sufficiently large $M$ at fixed stage.

For a proof give each mode of type $l$ independent occupation with probability $(1-q_l)q_l^k$ at $k\ge0$, $q_l=\exp(-\theta m_l)$. With $b_l$ modes of that type the probability of level $n$ is
$R_M(n)\exp(-\theta n)\prod_l(1-q_l)^{b_l}$. The mean level is $N+O(1)$ and its variance is $vM+O(1)$ with $v=\sum_l p_l m_l^2q_l/(1-q_l)^2>0$. The characteristic function is the product of $[(1-q_l)/(1-q_l e^{i m_l t})]^{b_l}$. On $[-\pi,\pi]$ outside any small neighborhood of zero its modulus is exponentially small in $M$, by the gcd and positive proportions. Near zero it is bounded by $\exp(-cMt^2)$ by Taylor expansion. After centering and substituting $t=y/\sqrt M$, the log characteristic function tends to $-vy^2/2$ for bounded $y$, since the cubic remainder is $O(M|t|^3)$. Fourier inversion and Gaussian domination give probability $(1+o(1))/\sqrt{2\pi vM}$ at $N+r$ for fixed $r$, and an upper bound $C_1/\sqrt M$ uniformly in $n$. This proves (7) and
$$
 M^{-1}\log R_M(N)\longrightarrow
 \theta e/h-\sum_l p_l\log(1-e^{-\theta m_l}).
 \tag{8}
$$

The exact multiplicities of our two groups divided by $R_M(N)$ tend to
$$
 W_i=d_i {L_i+s_i-1\choose s_i} e^{\theta\ell_i}.
 \tag{9}
$$
The value of $\theta$ is independent of the fixed $L_i$. Take $L_2$ sufficiently large and round $L_1$ to a nearest integer to
$d_2 {L_2+1\choose 2}\exp(\theta(\ell_2-\ell_1))/d_1$.
This makes $|W_1/W_2-1|<1/j$.

Even in the **enlarged** window of radius $2w_M$ around $E_*+eM$, the total multiplicity of all other states in the sector is $o(R_M(N))$. Indeed write $n=N+r$. The exact detuning is
$$
 \Delta+r h_M+k_1u_{1,M}+k_2u_{2,M}-z .
$$
For every fixed tuple outside the two designated choices this eventually lies outside the enlarged window by (6) and $w_M\to0$. This pointwise exclusion alone would be insufficient. For a tuple in the window we also have
$r\le C_2-c_2(\Delta+k_1+k_2)$ with $c_2>0$, since the tag frequencies are bounded below and $h_M$ is bounded above and away from zero at this stage. By (7), summing the normalized multiplicity bound over all integers below that upper bound gives at most
$$
 C_3\, d(\Delta)\, e^{-c_3(\Delta+k_1+k_2)}
 \prod_{i=1}^2 {L_i+k_i-1\choose k_i},
 \qquad c_3>0 ,
$$
where $d(\Delta)$ counts the core eigenspace before any parity split. This is summable by the finite-core Gibbs trace and polynomial growth at fixed $L_i$. Equivalently one can dominate the full series by the pre-summation bound $C_0 e^{\theta r}$ times the multiplicities and that upper-cutoff indicator. Dominated convergence proves the claim, without a Diophantine rate or a uniform gap at high core energies.

## 5. Removing the auxiliary degeneracies

For each $M$ separately, surround each target energy by a closed interval of radius between $w_M/12$ and $w_M/10$. Also take an outer interval about $E_*+eM$ of radius between $3w_M/2$ and $2w_M$. Choose endpoints off the unperturbed spectrum, possible by compact resolvent. In the selected sector the two inner spectral projections have ranks $(W_i+o(1))R_M(N)$ and normalized $A$-traces $a_i+o(1)$, by (4), (9) and the enlarged-window bound. The outer projection has rank $(W_1+W_2+o(1))R_M(N)$.

Make every added coupling nonzero and perturb all frequencies to rational independence. These changes can be arbitrarily small at each fixed $M$. In detail, at positive frequencies the common operator domain is that of total oscillator number. Changing frequencies gives a perturbation small in the graph norm and linear fields are infinitesimally number-bounded. The graph norms of the unperturbed Hamiltonian and total number plus identity are equivalent at fixed $M$. The resolvent identity with a Neumann series gives norm-resolvent continuity on compact contours off the spectrum. Ground energy is continuous as well, by the form bounds and the variational principle (locally the forms are bounded below by a positive multiple of total number minus a constant). These statements apply in each fixed sector. Consequently all three ranks persist and the normalized traces on the two inner intervals can be kept within $1/M$ of their previous values, by norm continuity of the finite-rank spectral projections. Require also $|E_0(M)-E_*|<w_M/20$. The actual shell then contains both inner intervals and lies inside the outer one.

Thus at fixed stage the two groups have shell proportions tending to $W_i/(W_1+W_2)$. The argument uses traces on disjoint spectral intervals. It survives arbitrary mixing inside each interval. An energy eigenbasis cannot mix distinct intervals.

Take the changes small enough that the added measures have $\sum_{\rm added}(1+\omega_k^{-1})|g_k|^2<1/M$. For the core frequencies take both absolute and relative perturbations below $1/M$, leaving the core weights fixed. Such choices exist by density of rationally independent finite lists, also with all required interior band conditions. Section 6 gives one more open dense condition if needed.

Finally choose increasing thresholds $M_j$ and use stage $j$ on $[M_j,M_{j+1})$. Choose each threshold large enough for all subsequent sizes **at that fixed stage** that

* the two proportions and normalized traces are within $1/j$ of their stage limits, and the log rank per mode is within $1/j$ of (8),
* the proportion of core and tag modes, the total rounding error in the mode proportions, and the maximum difference $|m_l(h_M-h)|$ are each below $1/j$.

Increase $M_j$ also so that the core contribution $M^{-1}\sum_{\rm core}(1+|\log\omega_k|)$ is below $1/j$. Every stage involves finitely many constants and a prescribed sequence $w_M\to0$, so these simultaneous choices are possible. Initial sizes can be filled arbitrarily. The unweighted law tends to $\nu$. The weighted measures retain their required weak limit and uniform integrability by the bounds above, using tightness of the approximants and relative control of the core frequencies near zero. Writing $\beta_j=\theta/h$ in (8), its defining equation becomes the one in (2) for the stage probability law $\sum p_l\delta_{m_l h}$. Monotonicity and continuity on the compact band give $\beta_j\to\beta$ and hence (2).

Along this single sequence the two fractions $f_{i,M}$ tend to $1/2$ and their trace means $b_{i,M}$ differ by at least $\delta-o(1)$. By the pairwise formula for variance, the variance in (1) is at least $f_{1,M}f_{2,M}|b_{1,M}-b_{2,M}|^2$. In particular its lower limit is at least $\delta^2/4$. For example, eventually the fraction with absolute error greater than $\delta/4$ is at least $\delta^2/64$, since the variance is eventually at least $\delta^2/8$ and the squared error is at most 4.

## 6. Symmetry check

Work within the fixed irreducible system block. Put $x=\operatorname{tr}X/d$, $Y=X-xI$ and $C_M=\sum|g_k|^2/\omega_k$ for the final system. A bath displacement removes the scalar field and leaves, up to a scalar,
$$
 H'_S+B_M+\lambda Y\phi_M,\qquad H'_S=H_S-2\lambda^2 x C_M Y.
$$
Product unitaries remain product unitaries in these coordinates. Suppose $U\otimes V$ commutes with this operator. The common domain is the spin space tensored with the number domain, so $V$ preserves that domain. Taking the partial spin trace gives $VB_MV^*=B_M$. Rational independence makes $V$ diagonal in the number basis. The vacuum diagonal then gives $UH'_S U^*=H'_S$. Equality of the nonzero simple tensors in the interaction forces $UYU^*=\pm Y$ and $V\phi_MV^*=\pm\phi_M$ with the same sign, by self-adjointness and the finite matrix norm. Every single occupation step has nonzero field matrix element, hence $V$ is constant up to phase for the plus sign and number parity up to phase for the minus sign.

For the plus sign $U$ is scalar by irreducibility. For the minus sign $\operatorname{tr}(H'_S Y)=0$ is necessary. If $x\ne0$ this excludes all but one possible $C_M$ since $\operatorname{tr}(Y^2)>0$. Avoid that point by changing an added coupling arbitrarily little in Section 5. If $x=0$, a sign-reversing $U$ is unique up to phase and has scalar square by irreducibility. Normalize it to the involution $S$ already treated. Thus there is no remaining separate free-mode or unitary product symmetry to average over. No classification of arbitrary nonproduct operators in the spectral commutant is needed or asserted.

## 7. Scope

The obstruction uses two different core energies or energy-parity spaces, a large number of ways to fit the rest of the energy into nearly commensurate modes, and a width tending to zero. The quantifier over discretizations permits making the last perturbations as small as necessary. The construction has no lower bound on individual couplings or on level spacings. The step from (6) to pointwise exclusion in Section 4 would fail for general widths bounded below. In particular the fixed-width weak theorem and exceptional-state example in [#4284](https://github.com/OpenRSI-Foundation/physics-commons/issues/4284) are compatible with (1).
