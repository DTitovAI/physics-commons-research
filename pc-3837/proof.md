# Heat conduction in a gas of colliding oscillators

## 1. Result

For [PC-3837](https://openrsi.foundation/openrsi-physics/commons/p/PC-003837/) consider two fixed lanes of length $L$ joined at their ends. There are $L$ particles, for any integer $L\ge6$. Each carries one internal harmonic oscillator. The translational dispersion is linear. Opposite streams meet at equal longitudinal position. They exchange internal energy by a Hamiltonian collision. The arrival times come from the motion of the particles. There is no bond clock, separate source of bulk digits or prescribed schedule. A small positional adjustment near one end is part of the deterministic wall. It removes the frozen flight gaps that would otherwise prevent a full physical basin.

Use unit speed and $k_B=1$. Fix any odd integer $n\ge3$ and set
$$
  c=\frac{n-1}{n+1},\qquad D=T_h-T_c,\qquad T_h>T_c>0.
$$
**Theorem.** This system has an invariant probability whose empirical basin has full Liouville measure, including the finite wall variables. Its time-averaged energy current through every interior cross section equals its stationary mean $J_L$ almost everywhere, with
$$
 \boxed{\quad \frac{D}{2[c(L-1)+7]}\ \le J_L\le\
 \frac{D}{2[c(L-1)+1]},\qquad
 \lim_{L\to\infty}LJ_L=\frac{n+1}{2(n-1)}D .\quad} \tag{1}
$$
In particular $n=3$ gives $D/(L+13)\le J_L\le D/(L+1)$. Equal bath temperatures give a stationary Gibbs law and zero mean flux. In the insulated system, conditional on the translational state and total internal energy, the internal dynamics over one circuit is mixing. This rules out a division of the heat into independent carrier energies, including by relabelling. See [the insulated-system proof](insulated.md).

This is an existence result for a hard-collision system with a specified phase space. The pair map for $n=3$ is the three-arc map of [Purohit](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.pdf), with the particles assigned the indicated roles. Our proof uses its digit property and adapts the transfer argument of that paper. The new ingredients concern the moving gas, its physical state with finite walls, and the conversion of its collision geometry to the two bounds in (1). [Scope and prior work](review.md) gives details.

## 2. Mechanics

Unfold the lanes to a positively oriented circle of circumference $2L$. The longitudinal position is $X=\min(s,2L-s)$ at track position $s$. The turns at $0,L$ are hot and cold, respectively. The turn only reverses the physical direction. In unfolded variables the particles keep their cyclic order. Work with indistinguishable particles, or fix a cyclic labelling once. Each consecutive gap is between $a=7/4$ and $b=9/4$. These fixed hard constraints are preserved by equal-speed flight. Use the open interiors throughout, omitting null cuts. With $p_i>0$ the unfolded momentum and $(x_i,E_i)\in\mathbb T\times(0,\infty)$ the phase in turns and action of the internal oscillator, set
$$
 \omega=\sum_i(ds_i\wedge dp_i+dx_i\wedge dE_i),\qquad H=\sum_i(p_i+E_i).
$$
Between events $\dot s_i=\dot x_i=1$. This is unit-speed translation on the positive branch and an isochronous oscillator in action-angle variables. The physical length, including the two fixed terminal layers, is $L$. The particle density per longitudinal length is one.

**Meetings.** At an interior crossing write the outward and returning phases as $x,y$, their energies as $U,V$, and set $S=U+V$, $z=x-y\bmod1$ in $[0,1)$. Put
$$
 d=\lfloor nz\rfloor,\qquad G(z)=-\int_0^z\lfloor nt\rfloor\,dt .
$$
Apply
$$
 y'=y+G(z),\qquad x'=y'+nz\pmod1,\qquad
 U'=(U+dS)/n,\qquad V'=S-U'. \tag{2}
$$
The positions and momenta are unchanged. This map has a unique full-state inverse off cuts. Recover $d=\lfloor nU'/S\rfloor$, then $z=(d+\{x'-y'\})/n$ and the remaining inputs. The full internal two-form is preserved, including variations of $S$. On the branch with index $k=d$,
$$
 \mathrm dy'\wedge \mathrm dS+\mathrm dz'\wedge \mathrm dU'
 =(\mathrm dy-k\,\mathrm dz)\wedge \mathrm dS+\mathrm dz\wedge(\mathrm dU+k\,\mathrm dS)
 =\mathrm dy\wedge \mathrm dS+\mathrm dz\wedge \mathrm dU .
$$
Equivalently the energy matrix and phase derivative are $M_d$ and $M_d^{-{\mathsf T}}$ with
$$
 M_d=\frac1n\begin{pmatrix}1+d&d\\ n-1-d&n-d\end{pmatrix}.
$$

To specify a Hamiltonian manifold, cut the opposite-lane crossing section $s_i+s_j=2L$ and identify the two sides by (2). This is symplectic gluing. In a collar use the flight time $t$ from the crossing and the state there. The form is $dt\wedge dH$ plus the restriction of $\omega$ to the section. The latter is preserved by the preceding calculation with the translational coordinates fixed. The Hamiltonian in the collar is the same on both sides and the vector field is $\partial_t$. One can also extend the identification along free flight since a simultaneous rotation commutes with (2). Take collars locally shorter than the times to other events. Disjoint simultaneous contacts commute. Remove branch cuts, ties of unrelated events and all their finite-time preimages as needed. The contact sections are transverse with relative speed two, and every particle makes finitely many contacts on bounded times as detailed below. All devices in the bulk are thus specified by an autonomous Hamiltonian, including the collisions.

**Thermal action.** At a turn with bath temperature $T$ use the phase itself. With $h=\lfloor2x\rfloor$ set
$$
 x'=2x-h,\qquad E'=W_{T,h}(E)=-T\log\left(\frac{e^{-E/T}+h}{2}\right). \tag{3}
$$
This is the ordinary invertible baker map in phase and exponential tail coordinate. The rule preserves a uniform phase times an independent exponential energy of mean $T$. It is local and deterministic. Both energy branches are increasing and nonexpanding. Branch one has derivative at most $1/2$. Both are increasing in $T$ in the weak sense, by $W_{T,0}=E+T\log 2$ and concavity of $w(u)=\log(2/(1+e^{-u}))$ with $w(0)=0$ for branch one. In particular
$$
 F_T(E)=\tfrac12(W_{T,0}(E)+W_{T,1}(E))\quad\text{has}\quad 0\le F_T'\le3/4 . \tag{4}
$$

**Hot wall, two additional operations.** Use two independent coordinates in $[0,1)$ with reference area measure on their square. They stay fixed between uses. Each supplies its own leading digit $h=\lfloor 2u\rfloor$ and is updated to $2u-h$ at use. At each hot turn use the first to update $p$ by the same $W_{T_h,h}$ rule. This has no effect on speed. The momentum is then unchanged all the way back to the hot end. It carries zero net heat across a cut over a round trip.

At a marker $\delta=1/2$ after each hot turn, use the second coordinate to reposition the next returning particle in the same terminal layer. Let $g$ be the gap behind the marker particle and $f$ the following gap behind that. Put
$$
 s_0=g+f,\quad l=\max(a,s_0-b),\quad u=\min(b,s_0-a),\qquad
 g'=\begin{cases}(g+l)/2 & h=0,\\ (g+u)/2 & h=1,\end{cases}
 \qquad f'=s_0-g'. \tag{5}
$$
Only the particle between these two gaps moves, from $X=g-\delta$ to $X=g'-\delta$, both in $[5/4,7/4]$. The formula is equivalently a fixed wall scattering on the incoming position using its two nearest gaps. The backward neighbour supplying the second gap is within distance $2b-\delta=4$ of the hot end. All these distances are independent of $L$. The move cannot skip a meeting. The departing particle is at $1/2$ and the preceding outward particle, if present, is at least at $a+1/2>7/4$. The returning order is unchanged. The cold wall has no positional or translational update.

For clarity the hot layer can be taken to extend to distance four. Even the wall event touching positions is energy preserving. Current can always be measured beyond it. If a cut intersects a jump path, count that crossing too.

**Equilibrium.** The Gibbs measure has uniform admissible positions, uniform phases, independent exponential momenta and internal energies of mean $T$, and uniform wall coordinates. At the marker the gap density is constant on the open slice of the box with sum $2L$. Given the other gaps, $g$ is uniform in $(l,u)$. In this coordinate normalized to the unit interval (5) and its wall coordinate are another invertible baker map. All section flux factors for the wall events are constant since the speed is one. Thus all the section identifications preserve equilibrium flux for equal temperatures, which proves stationarity under the flow. In the proof below we also obtain zero current. No random instruction is supplied to any wall.

## 3. The moving collision grid

Consider the section just before each marker operation. The next marker occurs after time $g'$ in (5). In successive such intervals each label appears in order, and in $L$ intervals every particle passes the marker and makes one hot turn. Use the return after $L$ intervals to fix the marked label. At each marker the next scheduled particle is still returning. A given particle undergoes only one positional change on its way back, by at most $b-a$. Thus in a time interval of length $s$ it makes at most $2+s/(2L-(b-a))$ circuits. On an outward flight it meets each of the other $L-1$ particles exactly once. Indeed at departure the other particles are strictly ahead in unfolded cyclic distance. For any such particle use its coordinate lifted ahead of the departing one. The sum of the two lifted coordinates increases from below $2L$ to above $2L$ when the departing one reaches $L$. It crosses $2L$ once. Formula (5) cannot jump across the contact condition in either direction. The order of meetings follows from the cyclic order. The same argument on the return, or the count using the lifts through the hot turn, gives $L-1$ meetings there as well. This bounds all event counts uniformly for fixed $L$ on bounded times.

At a crossing let $k$ be the number of consecutive gaps from the returning particle through the hot turn to the outgoing one. The total length of these gaps is $2X$. A particle leaving the hot end meets the one immediately behind it first, then the second behind it, and so on. Hence the successive ranks on every outward flight are $1,\ldots,L-1$. On a returning flight they are $L-1,\ldots,1$. This description holds with nonuniform and changing gaps.

For later use adopt the uniform gap law on the marker section with the two independent uniform wall coordinates. It is stationary by (5) and cyclic permutation. Each updated gap has mean $2L/L=2$, so the expected time to the same marked label is $2L$. Hot turns, cold turns and meetings of each particular rank all have intensity $1/2$ per unit time. For the ranks, count one event per departing particle, with at most $L$ unmatched flights at either endpoint of a time interval. Ergodicity is proved next.

## 4. The variables that determine the itinerary

Physicality here means weak convergence of empirical measures from Liouville-almost every initial point. For a marked label use the section before its marker operation. Coordinates there are the cyclic gaps with sum $2L$, all momenta, phases, energies and the two wall variables. The Lebesgue densities in those coordinates and the flow time are equivalent to Liouville measure. Use the product of the ordinary canonical volume and Lebesgue measure on the wall square as reference. Conditional probabilities below refer to initial ensembles. Use the return after $L$ markers. First consider the geometry and the two wall coordinates. Add the momenta $p_i$ with independent exponential reference laws at $T_h$.

**Gap synchronization.** The doubling maps supply two streams of independent fair bits under the reference area measure. Drive two gap vectors of the same sum by the same bits. At each pair update their difference is multiplied on those two coordinates by a nonnegative column-stochastic matrix. Indeed if $\eta\in[0,1]$ is the secant slope of the selected endpoint $l$ or $u$ as a function of $s_0$, then the first output difference is
$$
 \Delta g'=(1+\eta)\Delta g/2+\eta\Delta f/2.
$$
The two possible slopes sum to one since $l+u=s_0$. If the sums coincide take $\eta=1/2$ for either choice. Both diagonal entries are at least $1/2$. In a chosen direction the off-diagonal entry is at least $1/4$ with conditional probability at least $1/2$.

Use fixed cyclic labels for gaps. Every edge of their cycle is updated once per return. Over $L$ returns choose at each update a favourable direction along a spanning path toward one fixed gap, leaving unused edges unrestricted. The probability of satisfying all choices is at least $2^{-L^2}$, even when the choices adapt to the two input vectors. On this event the product has one row with every entry at least $4^{-L^2}$. To see this, route each column along at most one chosen step per return and use diagonal steps at all other times. A common row lower bound $\epsilon$ reduces the norm on zero-sum differences in $\ell^1$ by a factor at most $1-\epsilon$, by subtracting the common row mass. Otherwise the norm still does not increase. Thus the expected difference contracts geometrically in blocks, uniformly over starting points. The momenta synchronize by (4) with a factor at most $3/4$ in mean per return.

For precision, the stationary geometry and momenta can now be realized as a factor of the two-sided independent digit streams. Start a fixed number of returns in the past with any one interior gap vector and finite momenta. The expected difference between successive such approximations at the present is summable by the block estimate, since a single return adds at most $T_h\log2$ to each momentum. This gives an almost sure and $L^1$ limit. Coupling to the invariant reference law identifies its law as the uniform slice times the product exponentials. The unused bits give the current wall coordinates. This proves ergodicity of this part under the labelled return. In particular we have an ergodic schedule with bounded return times. The positional update was included precisely to avoid conditioning the answer on frozen initial gaps.

**Adding the phases.** Condition on this entire schedule. The oscillator phases evolve autonomously over it. The map (2) on phases is a continuous $n$-fold covering of the two-torus. Indeed $G(1)=-(n-1)/2$ is integral, and in $(z,y)$ the map is $(nz,y+G(z))$ modulo one. Each branch pushes uniform area on its strip to $1/n$ times uniform area on the torus. Free rotations preserve uniform phases and (3) acts on phase by doubling. Starting with product Haar phases, the successive digits are therefore independent and uniform on their respective alphabets, and the final phases are uniform independently of the digits already read. This also holds on every finite window of the stationary two-sided extension, conditionally on the schedule.

We need ergodicity for observables of the phases themselves, beyond the digit law. Every local inverse phase derivative in a meeting is $M_d^{\mathsf T}$, nonnegative with row sums one and diagonal at least $1/n$. At a thermal turn the corresponding row of the identity is halved. All inverse derivatives are nonexpanding for the maximum norm. Over any two labelled returns every particle has passed a thermal turn, and the number of events is bounded by some $K_L$ by Section 3. The inverse product has all row sums at most $1-\frac12 n^{-K_L}$. In fact, starting at the all-ones vector, the first halving of a given component creates a deficit of at least $1/2$ there, retained with at least the diagonal factor at every later multiplication. Increase $K_L$ if needed to include the turns.

The conditional transfer of a phase density averages it over the inverse images with equal weights. Lift a shortest path on the torus along all the inverse branches of the composed covering. This pairs the two fibres and contracts lengths by the preceding bound in every two returns, also across the finitely many affine pieces by continuity. Accordingly the image of any Lipschitz density approaches its constant mean uniformly, independently of the schedule. By $L^1$ contraction the analogous $L^1$ convergence holds for all integrable densities.

In particular the joint return with phases is ergodic. For functions of the form $f(\text{schedule})\,h(\text{phases})$ with bounded factors and mean-zero Lipschitz $h$, correlations with any bounded future observable tend to zero by the conditional transfer just proved. For constant $h$ use Cesàro correlations of the ergodic schedule, since the phases retain Haar law. Such products span a dense class. The invertible history extension is also ergodic, as seen by shifting finite windows into the future and using their density.

## 5. The stationary law and its basin

Over this history extend the dynamics of the internal energies to nonnegative values for taking limits. The updates (2) and (3) preserve coordinate order between two copies. At meetings they are nonexpanding in $\ell^1$, and at turns each has scalar Lipschitz constant at most one. In a block of two returns the event that all thermal digits are one has probability at least $2^{-K_L}$ conditionally on the schedule. On this event all the internal energy differences contract in $\ell^1$ by a factor at most $1-\frac12 n^{-K_L}$. Follow the diagonal mass of each column up to its own thermal turn, where at least half that mass is lost. Independently of this event the distance does not increase. This gives geometric contraction in mean for inputs determined by past digits. It also gives almost sure synchronization for **any** two finite inputs over almost every forward base path, since the favourable blocks occur infinitely often.

Start at zero far in the past. The present energy vectors increase with the length of history used and have bounded first moments. Indeed compare with a hot equilibrium started at the same past time, using the same digits and replacing both temperatures by $T_h$. Product exponentials of this mean are preserved in law at every step, conditionally on the schedule. This follows from uniform splitting of the fraction $U/S$ at fixed $S$ for two independent exponentials and from (3). Stationarity follows by shifting the starting return back one step and using continuity of the updates in energy for fixed digits. Thus the pullback limit is finite, stationary and a measurable function of the history. The same construction at equal temperatures gives the product exponential law by coupling to equilibrium and the contraction estimate. In this coupling the equilibrium vector at the starting time is sampled independently of all phases. At the observation instant the final phases are uniform independently of the entire digit history since the start. Passing to the limit gives the same independence from the limit energies, conditional on the schedule up to and including the instant just before any specified event. Monotonicity in temperature now sandwiches the actual energies between the two equilibrium versions, including at pre-event instants. In particular all energies are positive almost surely, and the event-conditioned means are between $T_c$ and $T_h$. The digit at the event is independent of its input energies given the schedule.

The full return law is ergodic as a factor of this history. Suspend it with the actual time to the next labelled return, normalizing by the mean $2L$. This gives the invariant probability of the continuous flow. Birkhoff's theorem applied to return integrals gives stationary time averages. For the physical basin, project stationary typical histories to the present base of gaps, momenta, wall coordinates and phases. Its marginal has positive density relative to section Liouville measure throughout the admissible interior. For almost every such base point choose a typical history above it. All other finite positive internal energies above the same point have the same future itinerary and converge to the reference trajectory in energy difference. Apply this to a countable convergence-determining family of bounded Lipschitz observables to obtain the same empirical law. The result extends between sections by the flight coordinates and nonsingular identifications. This proves the claimed full basin. At equal temperatures the construction recovers the equilibrium of Section 2.

The signed heat increments at the walls are integrable. Over whole returns the change in these increments between synchronized copies tends to zero by nonexpansion and the event count bound. The same conclusion holds for unbounded energy observables averaged at events. Endpoint stored energies divided by elapsed time tend to zero almost surely. For the stationary reference, the maximum stored energy during a return has finite expectation by the exponential bounds and bounded event counts, so this follows by the tail-sum bound and Borel–Cantelli. Synchronization gives it throughout the same basin. Conservation on the hot side of any cut beyond the terminal layer now identifies its integrated current per time with the hot input rate. Equivalently count particle crossings with their full energies, with the sign of the physical velocity. The translational channel contributes zero since momentum is unchanged from one hot turn to the next. These statements hold simultaneously for interior sections by the same bound on total storage.

## 6. Rank balances and the limit

Use event means, i.e. stationary sums per unit time divided by the event intensity. For outward travel let $A_k$ be the mean internal energy after rank $k$, with $A_0$ just after the hot turn. For return travel let $B_k$ be the mean on the reverse link from rank $k+1$ to $k$, with $B_{L-1}$ just after the cold turn and $B_0$ just before the hot turn. Every event of a given rank has exactly one predecessor of the indicated kind on each incoming path. Since all intensities coincide and flight energy is constant, its incoming means are precisely $A_{k-1},B_k$. Endpoint discrepancies over a long observation vanish by the storage bound. If the two members of a predecessor pair straddle the observation endpoint, the energy along that unfinished link is part of the stored energy. No assumption about independence of the two incoming energies is used.

The mean fraction sent to the opposite particle in (2) is $t=(n-1)/(2n)$ in either direction. The digit law gives
$$
 A_k=(1-t)A_{k-1}+tB_k,\qquad B_{k-1}=t A_{k-1}+(1-t)B_k .
$$
Hence $j=A_k-B_k$ is independent of $k$ and
$$
 A_{k-1}-A_k=B_{k-1}-B_k=\frac{t}{1-t}j=cj.
$$
At the hot turn, couple the incoming energy $E$ to a dominating equilibrium energy $Y$ of mean $T_h$ as in Section 5. Since the next digit is fair and $F_{T_h}$ is increasing with slope at most $3/4$,
$$
 0\le T_h-A_0=\mathbb E[F_{T_h}(Y)-F_{T_h}(E)]
 \le\tfrac34(T_h-B_0).
$$
Thus $j\le T_h-B_0\le4j$. The lower equilibrium comparison at the cold turn gives $j\le A_{L-1}-T_c\le4j$. Adding,
$$
 D=(T_h-B_0)+[c(L-1)-1]j+(A_{L-1}-T_c).
$$
In particular $j=0$ would force $D=0$. This proves $j>0$ for $D>0$, with
$$
 [c(L-1)+1]j\le D\le[c(L-1)+7]j.
$$
There is one hot turn per two units of time on average. The heat there per turn is $j$, since the translational momentum update preserves its exponential mean. Therefore $J_L=j/2$, proving (1). At equal temperatures the equilibrium law gives zero directly.

In particular the calculation is of the physical flux in a finite conductor. Rank is used to compute the heat input. It need not agree with a fixed spatial coordinate and we have made no local equilibrium assumption about a temperature field.
