# A local, finite-time test for a net power advantage

## 1. Question and answer

[PC-415](https://openrsi.foundation/openrsi-physics/commons/p/PC-000415/) asks for conditions under which coherent operation can improve a net thermal-machine figure of merit after paying for coherence and using matched resources. I answer the engine-power version. The result is a sufficient-condition theorem for specified hardware. It makes the competing time schedule free, even allowing zero reset time to the competing upper bound. Its use requires a local link and timing specification. No advantage over unrestricted classical physics is inferred.

Use units with $\hbar=k_B=1$. The working system is a line of $n+1$ hard-core sites with
$$
 H_0=E_h \widehat N-(\Delta/n) X,\qquad
 \widehat N=\sum_{j=0}^n n_j,\qquad X=\sum_{j=0}^n j n_j,
 \qquad \Delta=E_h-E_c>0,\quad E_c>0 .
$$
Here $n_j$ is the occupation projector and $n\ge2$. At the start of each work stroke the product occupation probabilities are $p_h,r,\ldots,r,p_c$, where
$$
 p_\nu=(1+e^{E_\nu/T_\nu})^{-1},\quad
 T_h>T_c,\quad p_h>p_c,\quad
 N=p_h+p_c+(n-1)r .
$$
The bus is the interior of the line. It must be cyclic, including its correlations, and cannot store fuel between cycles. Only the endpoints are put in contact with their respective heat baths during the reset. There is no contact during work. The operating task is mean useful work per elapsed time, with this spectrum, reset state and two strokes. Neither an extra bath nor an additional working particle is available.

All work controls preserve excitation number. Only neighbouring links can transport excitations. Each admits exchange of amplitude at most $g$, independently and in parallel. A link held alone at full strength exchanges a single excitation with probability $\sin^2(gt)$, reaching unity at $\pi/(2g)$. A common clock and timing budget per link are available. The admissible population controls are made precise in Section 2. Within the coherent hardware there is a second comparison against simultaneous controls limited in coherence range. Both classes get identical endpoint resources and may use arbitrary stroke lengths. All side information or controller memory must be restored, with no alternative work source. Crediting every unit of bare energy decrease and charging no control losses gives them an upper bound.

**Theorem.** Put $t_*=\pi(n+1)/(4g)$ and allow reset time $t_r=\pi/(2g)$ by two simultaneous resonant exchanges with fresh bath qubits. Let $D\ge0$ be the coherent machine's entire extra work charge per cycle, beyond signed drive work, and let $t_e\ge0$ include any extra time. Write $s=t_*+t_r+t_e$. If
$$
 D < D_{\rm cert}:=\Delta\left[p_h-p_c-\frac{g s}{n}N\right], \tag{1}
$$
then a cyclic coherent engine has strictly greater net power than every population competitor in Section 2 and every range-one competitor in Section 3. More generally replace $g$ on the right by $2g\cos(\pi/(b+2))$ for the range-$b$ comparison alone, $1\le b\le n$. This is a threshold for the certificate. The exact competing optimum may be smaller. The coherent cycle itself has positive power exactly when $D<\Delta(p_h-p_c)$.

## 2. A population speed limit including timed permutations

Admit stochastic, even history-dependent, scheduling on the configuration space of occupation strings. The following two local mechanisms can be interleaved on any schedule.

* A particle can hop to an empty right neighbour at conditional intensity at most $g$ per eligible particle. The same cap may be used on the left. Exclusion applies. These extra directed hops grant a stochastic competitor in addition to isolated use of the physical exchanges.
* Alternatively a neighbouring pair can be locked for a gate of duration $u$. The two sites are unavailable to other transfers while locked. For one occupied site the conditional probability of a swap is at most $\sin^2(\min(gu,\pi/2))$. Schedule and duration may depend on all past completed observations and on the input. All attempts take their elapsed time, including failures. Indivisible gates may run concurrently on disjoint sites. Arbitrary preprogrammed full swaps are included at their physical duration.

The gate cap follows for an isolated exchange with arbitrary phases and detunings by $|\dot q|\le2g\sqrt{q(1-q)}$ for the transfer probability from a definite input. Integrate the angle $\arcsin\sqrt q$ from zero. Random schedules and resets of the local phase between gates are allowed. One can enlarge the cap to $\min(gu,1)$ throughout the proof. Intermediate monitoring that converts a gate into subgates is included if each piece obeys its own conditional bound. Concurrent quantum evolution on overlapping links is treated separately below.

Let the work time be $t$. A gate on $10$ adds at most $gu$ in conditional mean to $X$, because $\sin^2 x\le x$ on $[0,\pi/2]$. Other inputs do not increase the bound. Right hops contribute at most $g$ times the integrated number of unlocked particles, by their compensator. Gate durations charged to particles and unlocked particle times do not overlap for the same particle. Their sum is bounded pathwise by $t\widehat N$ on the initial string. Taking expectations gives
$$
 \mathbb E[X(t)-X(0)]\le gtN,\qquad
 P_{\rm pop}\le g\Delta N/n. \tag{2}
$$
It suffices to take finite schedules and their limits. This also covers schedule randomization at a fixed deadline. For random cycle lengths correlated with the input the bound on the *ratio* would involve $\mathbb E[t\widehat N]$ instead. We require a predetermined work deadline for each cycle, independent of the fresh input. It can differ across cycles. The competitor is free to optimize it. Repeated cycles satisfy the bound by summing. This argument uses total displacement and does not require a tagged excitation to traverse the entire line. It accounts for interior relays, prearranged gates and feedback.

## 3. A speed limit on the same continuously driven hardware

Write $c_j$ for Jordan–Wigner fermions on the open chain. The nearest-neighbour exchange is $c_{j+1}^\dagger c_j$ and its adjoint. Allow all simultaneous complex exchange amplitudes of magnitude $\le g$, arbitrary terms commuting with every $n_j$, and pure dephasing or other operations preserving each site population instantaneously. No other term may supply a particle current. Suppose the one-body matrix $C_{ij}=\langle c_i^\dagger c_j\rangle$ has bandwidth at most $b$ throughout the work stroke. This includes the population-diagonal case and, at $b=1$, coherent evolution confined in this sense to adjacent sites. For the present gaps those off-diagonal matrix elements connect different bare energies. This is a restriction on an actual correlation matrix, not on how many controls are switched on.

By the commutator with $X$ and positivity of $C$,
$$
 |\partial_t\langle X\rangle|\le2g\sum_{j=0}^{n-1}|C_{j,j+1}|
 \le 2g\cos(\pi/(b+2))\operatorname{Tr}C. \tag{3}
$$
Indeed, take a Cholesky factor of $C+\epsilon I$. The elimination recursion preserves the lower bandwidth, so each column has at most $b+1$ consecutive positions. For each such column $z$, the sum of adjacent products of moduli is at most $\cos(\pi/(b+2))\|z\|^2$ by the sine eigenvectors of the path adjacency divided by two. Use the triangle inequality, sum over columns and let $\epsilon$ decrease to zero. The constant is sharp instantaneously, using a sine vector and consecutive phases differing by $\pi/2$. Trace is $N$. For $b=1$ this gives (2) without any disjoint-gate assumption. The same bound holds under time sharing at population-diagonal handoffs between the two models. One cannot combine two independent current budgets on the same occupied time.

A robustness variant follows by replacing $C$ by any banded positive $B$ of the same trace. The sum of adjacent moduli is a maximum of real traces against phased shifts of norm at most one. Thus add $2g\|C-B\|_1$ on the right of (3), using trace norm, and integrate. A strict violation of (2) on the continuous hardware requires some longer-range energy coherence. This makes the witness stronger than speedup over a particular dephased schedule.

## 4. Mirror stroke and complete thermodynamic ledger

Use the known engineered spin chain
$$
 K=\sum_{j=0}^{n-1}J_j(c_{j+1}^\dagger c_j+c_j^\dagger c_{j+1}),\qquad
 J_j=\frac{2g}{n+1}\sqrt{(j+1)(n-j)}\le g .
$$
In the lab during work take $H(t)=H_0+e^{-iH_0t}K e^{iH_0t}$, with the interaction off before and after. This is resonant exchange in the interaction picture, exactly, with only the common difference frequency $\Delta/n$. On the one-particle space $K=4g S_x/(n+1)$ for spin $n/2$. The rotation by $\pi$ mirrors the sites with a common phase $(-i)^n$, as seen by realizing that spin as $n$ symmetric spin halves. Commuting a quadratic Hamiltonian through a creation operator gives the same one-body rotation, hence any fermionic occupation string reverses up to phase. The diagonal product ends with the endpoints swapped, interior exactly restored and no correlations. At short times the first bond develops a nonzero off-diagonal derivative when $r\ne p_h$. If $r=p_h$ the final bond does so instead.

The input carries zero energy coherence. The drive creates and removes it within the work stroke. For this prescribed-work model the signed input is the full integral of $\operatorname{Tr}\rho\,dH$, including switching. Unitary evolution makes this equal to the change in mean energy between bare endpoints. The interaction expectation is constant in the interaction picture and initially zero, so both switching jumps have zero mean work. There is no separate free energy supply to prepare a coherent state. The resulting drive input is $-\Delta(p_h-p_c)$, with negative input credited as work recovered. In fact the bare energy decreases monotonically. The occupation vector evolves from a uniform background $r$ plus the two excesses at the endpoints. Rotating $S_z$ gives
$$
 \langle X(t)-X(0)\rangle
 =\tfrac n2(p_h-p_c)\left[1-\cos(4gt/(n+1))\right].
$$
Thus there is no cancellation of large positive and negative mean drive work hidden in this expression.

Reset by simultaneous full-strength resonant endpoint exchanges for $t_r$. Each commutes with the corresponding total bare Hamiltonian, has zero initial interaction expectation and returns the endpoint to its assigned Gibbs state with no correlations. Phases of the swaps are immaterial on diagonal inputs. Fresh resonant bath units are the specified thermal resource. Ideal signed reset work is zero. For any competitor compatible with the reset condition the contact has no positive work output. With heat into the coherent machine positive,
$$
 Q_h=E_h(p_h-p_c),\qquad Q_c=-E_c(p_h-p_c).
$$
Losses $D$ paid from work and dumped to the cold sink add $-D$ to the net cold heat. Thus $W_{\rm net}=Q_h+Q_c-D$ and $P_{\rm net}=W_{\rm net}/s$. This proves (1) by (2)–(3). Its net efficiency is $W_{\rm net}/Q_h$, below Carnot because $p_h>p_c$ implies $E_h/T_h<E_c/T_c$. No efficiency separation is claimed. With a fixed total loss of $0.01$ in Section 5, even an extra time of $0.4$ leaves (1) strict. This is an allowance for added idle time with the exchange off, not a claim of robustness to arbitrary gate errors. For unitary number-conserving work and a cyclic product bus there is also a gross check. Conservation of total excitation statistics and cancellation of the common bus generating polynomial fix the two endpoint probabilities of 00 and 11. Unitary evolution and a common product bus fix the spectrum of the two-endpoint state by cancellation of power traces. In the one-excitation block, its two eigenvalues are therefore unchanged. Maximum population transfer is the full interchange attained here.

As in conventional prescribed-drive thermodynamics the work port is ideal and reversible in its signed exchange. Its operation is a separate engineering budget. Charge all additional work for phase preparation and stabilization, control electronics, switching, maintenance, actuator restoration, any work conversion loss, and resetting control memory to $D$. Time beyond the explicit interactions enters $t_e$. If a source is consumed it must be restored or fully debited. The theorem is conditional on these bounds. It does not assume the power drawn by an actual controller can be deduced from a Hamiltonian norm, nor does it give an autonomous implementation with a finite reference. Both machines have the same per-link strength, phase and timing permissions and reservoir access. The upper bound even waives the competing overheads.

## 5. Positive-cost instance and failure tests

Take $E_h=2,E_c=1,g=1,n=16$, $T_h=2/\log 2$, $T_c=1/\log 1023$ and $t_e=0$. An interior qubit can be initialized thermally at the cold temperature with gap 2, then switched to its working gap while diagonal. Hence $r=1/(1+1023^2)$ is attainable with finite start-up resources and stays invariant. Identical initialization is available to the competitor. A finite one-time debit divided over many cycles vanishes, or it can be included explicitly in the remaining margin. No pure ancillary fuel is replenished.

For an explicit lossy-control law use a fixed charge $1/500$ per cycle for the common clock, phase and all fixed losses, including reset operation, plus a drive loss of $1/20000$ energy units per unit of dimensionless exposure. This is a specified hardware law in the example, not an empirical estimate. Its total is
$$
 D=\frac1{500}+\frac1{20000}\int_0^{t_*}\sum_j J_j^2/g\,dt
   =\frac1{500}+\frac{\pi n(n+2)}{120000}.
$$
Here $N=0.334324229\ldots$, $s=19\pi/4$, $D=0.009539822\ldots$ and $D_{\rm cert}=0.020545829\ldots$. In particular even the conservative debit $0.01$ works, by direct substitution and $\pi<22/7$. The example delivers $0.021632805\ldots$ per unit time against an upper bound $0.020895264\ldots$. The loss budget may include an amortized start-up contribution smaller than the unused margin.

The comparison gives the competitor the same physical local exchange and extra directed stochastic moves. A system able to propagate classical signals or continuous work at a different transport speed requires an independent bound on that speed. If the competing drift budget increases by a factor $\lambda$, the corresponding guarantee requires $\lambda<P_{\rm net}/(g\Delta N/n)\simeq1.0353$ here. With a direct endpoint link a population swap followed by the same reset takes $\pi/g$ and already beats this long chain at small losses. An alternative cold temperature $1/\log 63$ with the same preparation rule also loses the strict certificate. Failure of (1) alone does not prove a reversal. Classical wave networks with phases, nonlocal gates, variable particle injection, simultaneous bath-driven engines and using the bus as a consumable are outside the comparison.

## 6. Relation to prior work

* The [Roadmap on Quantum Thermodynamics](https://arxiv.org/abs/2504.20145) asks about a genuine power or efficiency advantage after coherence generation. [Uzdin, Levy and Kosloff](https://arxiv.org/abs/1502.06592) give a coherent power signature in the small-action regime. [Brandner, Bauer and Seifert](https://arxiv.org/abs/1703.02464) treat linear response. This finite rotation uses neither approximation.
* The perfect-transfer coefficients and mirror operation are due to [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131) and [Albanese et al.](https://arxiv.org/abs/quant-ph/0405029). They supply the transfer mechanism here.
* [Almanza-Marrero and Manzano](https://arxiv.org/abs/2403.19280) and [González et al.](https://arxiv.org/abs/1810.04174) motivate specifying which classical replacements are allowed. [Qian, submission 3067](https://github.com/OpenRSI-Foundation/physics-commons/issues/3067), particularly Section 5, discusses constrained controls and the difference between constant stochastic rates and timed permutations. The additional result here is a displacement certificate against whole schedules including timed swaps, a simultaneous banded-correlation bound on the same wire and a finite positive cost interval even with faster competing cycles. No priority claim is made for the mirror or for the general observation that coherence can enhance engine power.
