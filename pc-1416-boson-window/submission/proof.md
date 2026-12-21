# A robust output population for Bose-Hubbard scattering on sparse graphs

## 1. Statement

This is a construction for the dynamical-observable option of [PC-1416](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1416). Use the gate graphs, dual rails, input preparation and scattering analysis of [Childs, Gosset and Webb (CGW), arXiv:1205.3782](https://arxiv.org/pdf/1205.3782). We change the error analysis, environment and output interval. The geometry encodes a circuit. The dynamics only uses uniform hopping and on-site interactions, with no register advancing a program counter and no time-dependent gate instructions.

**Theorem.** Given a circuit of acceptance probability $p_C$ compiled into $g\ge1$ CGW blocks on $n$ computational bits and a mediator, put $N=n+1$. Count compilation and an optional final straight block in $g$. For all sufficiently large allowed packet lengths $L$, a graph of bounded degree on $O_R(NgL)$ sites, $N$ bosons and evolution time $T=O(gL/a_-)$ suffice. All constants here are uniform in the circuit. The nominal Hamiltonian is
$$
 H=\sum_{\{v,w\}\in E}(a_v^\dagger a_w+a_w^\dagger a_v)
    +\frac{2+\sqrt2}{2}\sum_v n_v(n_v-1),\qquad n_v=a_v^\dagger a_v .
$$
Use units with $\hbar=1$. The output effect is
$$
 F={\bf1}\{\textstyle\sum_{v\in W_1} n_v\ge1\},
$$
where $W_1$ is the straight output arm for logical one of the designated bit, including its extension. A spatially resolved occupation measurement and a binary threshold suffice. This is a bounded population event on a region, not a single-site density. The initial state consists of one known packet in each input rail pair for a basis input and vacuum elsewhere.

The actual Hamiltonian has common multiplier $a(t)\in[a_-,a_+]$ on $H$, with $0<a_-\le1\le a_+$ and $R=a_+/a_-$ fixed. This freedom includes an unknown varying time scale with a fixed fractional spread. In addition one can include all of the following simultaneously, in laboratory time. Use $\mathcal D[J](\rho)=J\rho J^\dagger-\{J^\dagger J,\rho\}/2$ and sum this generator over jump operators.

* Allow $J_v=\sqrt{\gamma_v(t)}a_v^3$ at every site, extra on-site real energies and diagonal jumps vanishing on occupations $0,1,2$, and collective diagonal jumps depending only on total number. These terms have no rate factor in the error bound. Coefficients are measurable and bounded for each finite experiment, with no prescribed common upper bound. No loss record is used.
* Allow the second quantization of a Hermitian one-particle error of operator norm $\le\delta(t)$, and changes $|\Delta U_v(t)|\le b(t)$ in the coefficient of $n_v(n_v-1)/2$. For a bounded-degree hopping graph the one-particle norm can be bounded by the maximum absolute row sum.
* Allow one-body loss $\sqrt{\lambda_v}a_v$, number dephasing $\sqrt{\mu_v}n_v$ and pair loss $\sqrt{\kappa_v}a_v^2$, with nonnegative rates bounded by $\lambda(t),\mu(t),\kappa(t)$, respectively.

For preparations in the sector of at most $N$ particles let $\epsilon_{\rm in}$ be trace distance from the specified input. Let $\epsilon_{\rm out}$ bound the operator-norm error of the binary effect. At one predetermined time, uniformly over all these disturbances, the actual click probability $P$ satisfies
$$
 |P-p_C|\ \le\ C_R g N L^{-1/4}+\epsilon_{\rm in}+\epsilon_{\rm out}
 +\int_0^T\!\big[N\delta+b+N\lambda+(N+2)\mu+2\kappa\big]\,dt .          \tag{1}
$$
The same estimate holds for the model compressed to the three states $0,1,2$ at every site with hopping projected to that space. In the compressed model the local three-body terms vanish identically. In the boson model they can act on the actual state. The proof never assumes that the latter stays in the compressed space.

For fixed speed bounds take $L$ of order $(gN/\epsilon)^4$ with a sufficiently large constant, rounded to the packet convention in CGW. Keeping the remaining terms within a separate budget $\epsilon$ gives total bias at most $2\epsilon$. Thus the integrated tolerances depend on the type of perturbation. For example constant-in-time hopping errors of order $\epsilon/(NT)$ and interaction errors of order $\epsilon/T$ suffice with suitably small prefactors, while the common time variation and three-body loss can have fixed strength. Independent shots add the usual inverse-square sampling cost. Computing the probability at constant additive precision $1/12$ is BQP-hard in the worst case for suitably small fixed budgets. The classical exclusion uses $\mathrm{BPP}\ne\mathrm{BQP}$.

The nominal observable is itself the exact population probability of the ideal finite engineered system. Its distance to $p_C$ is bounded by the first term in (1), so (1) also bounds the error relative to that nominal observable after adding that first term once more. Section 6 gives a separate, conditional-on-number readout for larger one-body loss. The main statement uses all shots.

## 2. What is used from scattering theory

Use the original graph of CGW, Appendices B, D and E, without the optional planar changes. We detail the input from that work because a final fidelity bound for a closed system alone would not justify (1).

* The one-particle momenta on the incoming computational and mediator rails are $-\pi/4$ and $-\pi/2$ in the forward coordinate. The rectangular packets have $L$ sites with modulus $L^{-1/2}$. The kinetic energy on a straight rail is $2\cos k$. For the specified interaction the two-body phase factor is $-i$ (CGW Appendix B). CGW give a universal circuit compilation, scattering switches, synchronizing lengths and times $t_j=O(L)$ per block. A type I block is a collection of one-particle rail pairs with single gates or free paths. In type II one pair of encoded particles interacts and all the others propagate separately. Group both rails of each logical unit, even when disconnected. There are at most $N$ groups. Each group holds one particle, except at most one group holding two. No group has more than four input basis labels.
* Isolate one block including its long leads. With the exterior edges removed, different groups have disjoint sites and disjoint dynamics. Let $I_c,O_c$ be normalized input and output packet isometries of group $c$, $V_c$ its logical gate (absorbing a common phase), and $H_c$ its isolated Hamiltonian in the prescribed number sector. Let $B_c$ denote the outer ends of its input and output paths. One may include ends with no exterior neighbor. Put $d_c(X)$ equal to the minimum graph distance of any particle in configuration $X$ from $B_c$, using the isolated graph. Write $P_c(\ell)$ for projection onto $d_c(X)\le\ell$. For some fixed $\sigma>0$ the estimates used are
$$
 \|e^{-it_j H_c}I_c-O_c V_c\|\le C L^{-1/4},\qquad
 \sup_{0\le s\le t_j}\|P_c(\sigma L)e^{-is H_c}I_c\|\le C L^{-1/4}.     \tag{2}
$$
The input and output rectangles themselves are outside this collar, choosing $\sigma$ small enough. Constants are for a finite set of group designs with their prescribed length scaling.

Here are the locators and the deduction of the second inequality. The lead margins $M(k)$ of CGW Appendix D and Figures 10–12 grow linearly in $L$. For a type I group the moving approximants in Appendix E.3 are supported away from the outer ends by a linear margin throughout. This is the single-group version of the support argument of E.5.1, equation (36). For the participating type II group use E.4, including (35) and Figure 16. On the bypass paths and noncolliding inputs the independent moving packets have the same exterior margin. In the colliding case, up to $t_A$ the moving packets scatter through the entrance switches, travelling away from the input ends. From $t_A$ to $t_B$ the comparison is on the central path, with both packets a linear distance from its truncated ends. From $t_B$ to the exit the switch calculation is reversed in geometry, with the outgoing rectangles stopping a distance $M(k)$ up to bounded rounding from the output ends. Throughout these three intervals the approximants used for the isolated block have support outside a fixed linear collar of its outer endpoints. The uniform errors in the one- and two-particle scattering and truncation estimates of E.1–E.4 are $O(L^{-1/4})$ on these fixed-particle graphs. Errors at the two joins propagate isometrically. These are also the interior-support inputs to E.5.2. Taking a smaller common margin absorbs bounded displacements. The same estimates at the final time give the first part of (2), including the phase in the colliding case. Passing from the basis estimates to operator norms costs at most the square root of the group code dimension, at most two. We use (2) **before** concatenating many particles or blocks.

Adjacent blocks share the last and first $2M(k)+L$ vertices of their leads in the composition of CGW E.5.3. Output code and next input code agree there with the prescribed phase conventions. For each isolated block every omitted hopping term incident to it has an endpoint at its outer cut. This statement concerns edges, even when there is a long shared path. The count of sites is $O(NL)$ per block. A final identity block can be appended so that every final particle is on a separate pair of straight output rails.

## 3. A comparison state immune to the high-occupation terms

Fix a block. Choose a real cutoff $0\le M_c\le1$ acting diagonally in configuration space as a function of $d_c$. It is zero for $d_c\le\sigma L/4$, one for $d_c\ge\sigma L/2$, linear in between. It equals one at infinite distance. A hop changes the distance by at most one on connected configurations. For the isolated one- or two-particle Hamiltonian the absolute hopping row and column sums are bounded by a constant independent of $L$, including bosonic square roots. The on-site potential commutes with $M_c$. Consequently
$$
 [H_c,M_c]=[H_c,M_c]P_c(\sigma L),\qquad
 \|[H_c,M_c]\|\le C'/L,                                               \tag{3}
$$
for large $L$, by the row and column sum bound. Both endpoints of every hop with a nonzero mask difference lie inside the collar. In particular the support projection in (3) is available on the **input** side of the commutator.

Use the contraction $W_c(s)=M_c e^{-isH_c}I_c$. Equation (2) and (3) give
$$
 W_c(0)=I_c,\qquad
 \|W_c(t_j)-O_cV_c\|\le C L^{-1/4},\qquad
 \|(i\partial_s-H_c)W_c(s)\|\le C' L^{-5/4}.                           \tag{4}
$$
The derivative involves the exact isolated solution. No estimate for the derivative of an asymptotic scattering error is required.

Embed the tensor product of all $W_c$ into the boson Fock space of the full graph, with exterior vacuum. This is the canonical factorization over disjoint sets of sites, so there is no particle-label or factorial loss. Apply this map to the ideal logical input of the current block, possibly entangled across all groups. Call the resulting vector $\chi(s)$. Its norm is at most one. Omitted hopping terms kill it since their cut endpoints and the exterior are empty. The exact unperturbed Hamiltonian acting on this vector therefore agrees with the sum of isolated terms. Differentiate the product, using (4) on the affected factor and contraction on every other factor. Also telescope its endpoint against the product of the ideal output maps. This gives
$$
 \|(i\partial_s-H)\chi\|\le C N L^{-5/4},\qquad
 \|\chi(t_j)-\psi^{\rm ideal}_{j,\rm out}\|\le C N L^{-1/4}.            \tag{5}
$$
The full Hamiltonian norm on the $N$-particle sector never multiplies a tail error here. For comparison, applying the full norm as in the sufficient bound after CGW (19) gives the stated $O(n^{12}g^4)$ packet length there at fixed accuracy, for their gate counting convention. Our length estimate uses $g$ counted in blocks. We make no optimality claim for either size.

In every configuration of $\chi$ no site carries three particles and at most one site carries a pair. Indeed distinct groups use distinct sites and only one group can contain two particles. The same holds for the isolated action on $\chi$, so compression to occupation at most two changes neither side of (5). These are properties of the trial vector on each interval, not restrictions imposed on the exact unrestricted solution.

## 4. Uniformity in the elapsed time

Let $S=\sum_j t_j=O(gL)$. Observe at the single laboratory time $T=S/a_-$. The effective time $s(t)=\int_0^t a(v)\,dv$ then lies at readout in $[S,RS]$. Extend every outgoing path by at least $\lceil2(R-1)S\rceil+2L+10$ sites, with no crosslinks. This also accommodates the mediator. The extension adds $O_R(NgL)$ sites and only changes an omitted edge at the final block cut.

We need uniform control on the entire extra interval, since a final-time approximation at $S$ does not by itself prove the claim. For a final rectangular packet use forward coordinate $x$, starting point $x_0$ and carrier $k$. Put $b_0=\lceil\sqrt L\rceil$. Choose a fixed $C^2$ function $s_0$ equal to zero on $(-\infty,0]$, to one on $[1,\infty)$ and to $10t^3-15t^4+6t^5$ in between. Define
$$
 w(y)=s_0(y/b_0)s_0((L-1-y)/b_0),\qquad
 \xi_x(v)=L^{-1/2}e^{ik(x-x_0)-i(2\cos k)v}w(x-x_0-v_k v),\qquad
 v_k=-2\sin k .
$$
Here $v$ is extra effective time after $S$. Keep any original constant phase on the packet. The envelope occupies at most $L$ lattice sites even for fractional translations, so the norm is at most one. At zero extra time the vector error from the original rectangle is $O(\sqrt{b_0/L})=O(L^{-1/4})$. All supports stay at least one edge away from the junctions and terminal ends for $0\le v\le(R-1)S$.

The zero- and first-derivative terms in the two neighboring amplitudes are $2\cos(k)w$ and $2i\sin(k)w'$, exactly the terms in $i\dot\xi$ after factoring out the carrier and normalization. The remaining pointwise error is $O(L^{-1/2}b_0^{-2})$ on only $O(b_0)$ sites near the two transitions, zero elsewhere. Thus the norm residual is $O(L^{-1/2}b_0^{-3/2})=O(L^{-5/4})$ at every extra time. Each rail remains disjoint, so tensoring these packet maps gives a contraction with residual $O(N L^{-5/4})$ and initial replacement cost $O(N L^{-1/4})$. All occupations are at most one here. At the readout time distinct logical basis strings still have disjoint occupation supports and the squared norm of each single packet differs from one by $O(b_0/L)$. Hence the trial expectation of $F$ differs from $p_C$ by $O(N L^{-1/2})$.

## 5. Open dynamics for the entire experiment

There is no particle gain, so the subspace up to $N$ is finite dimensional and invariant. Write $\rho$ for the exact state. On each interval form $\sigma(t)=|\chi\rangle\langle\chi|$ at its local effective time, using the translated comparison in Section 4 after $S$. This operator may be subnormalized. Write $\mathcal L_t$ for the actual generator. For any interval $[t_0,t_1]$,
$$
 \tfrac12\|\rho(t_1)-\sigma(t_1)\|_1
 \le \tfrac12\|\rho(t_0)-\sigma(t_0)\|_1
   +\tfrac12\int_{t_0}^{t_1}\|\dot\sigma-\mathcal L_t(\sigma)\|_1\,dt . \tag{6}
$$
Variation of constants and trace-norm contraction on Hermitian inputs by completely positive trace-preserving propagation prove (6). It is important that the source is evaluated on $\sigma$, with the exact noisy propagator applied afterwards.

The defect from $a(t)H$ contributes at most $a(t)$ times the vector residual of (5) or Section 4 to the integrand including its half factor. This follows by differentiating the outer product and using $\|\chi\|\le1$. The three-body loss, the additional terms supported at occupations at least three and the collective dephasing all give zero on the trial density. For the latter, total number is exactly $N$ along the trial path. There is no estimate of a large loss rate times the leakage of the true state.

For clarity, the other perturbation bounds are as follows.

1. A Hamiltonian error $E$ costs at most $\|E\chi\|$ per unit time. The lifted one-body error has norm at most $N\delta$. On the trial support $\sum_v n_v(n_v-1)/2\le1$, giving the term $b$ even though the operator norm on the whole sector could be quadratic.
2. For a sum of jumps let $A=\sum J^\dagger J$. If $\|A\chi\|\le B$, the positive recycling term has trace $\langle\chi|A|\chi\rangle\le B$ and the half-anticommutator has trace norm at most $B$. The half trace norm cost is at most $B$. On the support used here,
$$
 \sum_v n_v=N,\qquad \sum_v n_v^2\le N+2,\qquad
 \sum_v n_v(n_v-1)\le2.
$$
The corresponding positive diagonal operators are thus bounded on the support by $N\lambda,(N+2)\mu,2\kappa$.

At each join replace the trial endpoint by the next ideal input. The half trace norm cost is at most the vector error for vectors of norms at most one. These joins are solely in the comparison, with no intervention on the physical system. The total including the switch to smooth output packets is $O(gN L^{-1/4})$. The integrated vector residual is at most $O(N L^{-5/4})\int_0^T a(t)\,dt=O_R(gN L^{-1/4})$.

One minor normalization issue matters. For an effect the usual half trace norm bound uses equal traces. At the final point,
$$
 |\operatorname{Tr} F(\rho-\sigma)|\le
 \tfrac12\|\rho-\sigma\|_1+\tfrac12(1-\operatorname{Tr}\sigma).
$$
The extra term is $O(N L^{-1/2})$ by Section 4. Together with the input and measurement costs, (6) proves (1).

## 6. A loss tradeoff and a failure test

For a separate protocol suppose the preparation is exactly in sector $N$, the one-body loss rate $\lambda(t)$ is the same at all sites, and total number is resolved without additional error. Other terms remain number preserving or lowering as above. Let $\Pi_N$ project onto sector $N$ and let $\rho^0$ have just this uniform one-body loss removed. There is an exact identity
$$
 \Pi_N\rho(T)\Pi_N = e^{-K}\Pi_N\rho^0(T)\Pi_N,\qquad K=N\int_0^T\lambda(t)\,dt .
$$
The equation for the top sector is autonomous since no higher sector can feed it. One-body recycling vanishes in this equation and the anticommutator is the scalar $-N\lambda(t)$ multiplying the sector density. This proves the identity, also in the presence of pair and triple loss.

Suppose the budget in (1) with $\lambda=0$ and exact effects is $\beta<1/2$, enlarging $C_R$ if needed. The same proof with $\Pi_N$ as the effect gives $\Pr_0[N]\ge1-\beta$, since the trial vector remains in that sector. Thus keeping shots with number $N$ costs a factor at most $e^K/(1-\beta)$ in expected repetitions. Their conditional law is unchanged by uniform one-body loss and the conditional click probability differs from $p_C$ by at most $2\beta$. Indeed removing outcomes of total probability $\le\beta$ changes a binary probability by at most $\beta$. Polynomial cost persists for $K=O(\log(gN/\epsilon))$. A Chernoff bound on retained shots gives the same order up to the confidence factor for a fixed trial budget.

Conversely, for uniform one-body loss $\lambda_*>0$ the expected number at time $T$ is at most $N e^{-\lambda_*T}$, by the generator applied to total number. All additional losses have the same sign. Thus a zero estimate suffices for the unconditioned actual click probability to that error. Retaining $N$ particles has probability at most $e^{-N\lambda_* T}$. This rules out a fixed uniform single-particle lifetime for this long-time readout at growing size. A high three-body loss rate and a high one-body rate are not interchangeable.

## 7. Resources and classical comparison

The circuit-to-graph map in CGW is uniform. Its elementary gate simulations use the mediator and a polynomial number of blocks, with bounded-degree graph templates and lengths computed by rounding prescribed multiples of $L$. A computational input uses $N$ disjoint packets. An individual one-particle packet can be prepared with $O(L)$ neighboring two-mode rotations and phases, by splitting off the required amplitude successively down a path. All other modes begin in vacuum. A polynomial gate precision budget for preparation suffices by telescoping, or it can be charged directly to $\epsilon_{\rm in}$. This assumes access to state preparation separately from the autonomous evolution. Estimation of $F$ to sampling error $s$ with failure probability at most $\zeta$ uses $\lceil\log(2/\zeta)/(2s^2)\rceil$ independent preparations, evolutions and readouts by Hoeffding. The same concentration argument applies to independent runs with different allowed biases, taking their mean. Building and reading the graph costs polynomial resources for inverse-polynomial requested error.

For a BQP promise computation use the universal family above, absorbing any gate approximation into a small constant part of the bias. Choose parameters so the total bias from the promised acceptance probability is at most $1/24$. An estimate with error $1/12$ therefore distinguishes acceptance at least $2/3$ from at most $1/3$ by comparison with $1/2$, with the estimator's success probability. Such a uniform classical randomized polynomial-time estimator on the family would imply $\mathrm{BPP}=\mathrm{BQP}$. This works even for an explicitly specified nonzero constant three-body loss rate at all sites, fixed common speed and zero weak perturbations. The worst-case reduction requires no access to unknown disturbances and no representation of arbitrary functions as classical inputs. It also applies to estimating the ideal finite-model probability. The unknown-error statement is a uniform guarantee for the experimental estimate.

The construction does not establish an advantage on generic homogeneous lattices, tolerance to fixed unstructured control noise at every site, or practical feasibility at the asymptotic sizes. The earlier [#358](https://github.com/OpenRSI-Foundation/physics-commons/issues/358) and [#4896](https://github.com/OpenRSI-Foundation/physics-commons/issues/4896) use different programmed dynamics. Universality and the underlying collision are CGW's results. The added argument uses interior masks per small group, propagation of a subnormalized comparison through the full open dynamics, and the long readout window. See the accompanying [scope and source comparison](../review.md).
