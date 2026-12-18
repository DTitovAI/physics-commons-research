# A controller-gated logical barrier with an exact exponential quantum storage time

Denis Titov · Independent researcher · PC-5559

## 1. Claim and scope

**Partial result for [PC-5559](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5559).** The counterexample uses a restricted class of Davies baths. At a crossing of a fixed logical representative, the bath couples a single-edge Pauli flip multiplied by a local projector onto open controller states. The choice of representatives enters these couplings. The value 3 is the minimum barrier **over the gated transitions only**. With ordinary single-qubit Pauli errors the Hamiltonian barrier is 2 and this example has no exponential storage time under standard unsuppressed local rates (§§5 and 8). It leaves the general necessity question for that model open. The exponential time comes from the controller's entropic exit bottleneck. The toric code realizes the logical degrees of freedom, distance and crossing paths used in the proof. Its topological properties are not the mechanism for that bottleneck.

Fix any finite inverse temperature $\beta>0$ in units where one check violation costs one. There is a two-dimensional family with qubits only, a finite-range stabilizer Hamiltonian, bounded local terms and an ergodic local Davies bath such that

* the ground code has two logical qubits and distance $L$,
* the least logical barrier for the controller-gated transitions is exactly 3,
* for every fixed $0<\delta<1$ the optimal storage time satisfies
  $$
  \lim_{L\to\infty} L^{-1}\log t_\delta(L,\beta)=\log(1+e^{-\beta}).
  \tag{1}
  $$

Here the error at time $t$ is the infimum, over final decoding channels, of the diamond norm distance of the encoded, stored and decoded channel from the identity on the two qubits. Take $t_\delta$ to be the supremum of times with error at most $\delta$. The lower bound protects arbitrary entanglement with a reference. The upper bound also rules out reliably retaining a single qubit in a subspace of this ground code at the indicated late times. The optimal error is nondecreasing by composition of channels.

The construction uses **local kinetic constraints**. Every elementary transition flips one physical qubit, sometimes conditional on nearby qubits. Each allowed move has a rate bounded below at fixed temperature, uniformly in size. A forbidden move can have zero rate. We do not assume uniform access to every unconditioned single-site Pauli. The data are toric-code qubits. The controls have diagonal Pauli checks. There is no claim of robustness to arbitrary additional bath channels, or of an equilibrium ordered phase. The temperature is fixed before taking the size limit.

## 2. The data and four cuts

Use the square $L$ by $L$ torus, $L\ge3$, with one data qubit per edge. Write $h_{ij},v_{ij}$ for the horizontal and vertical edges starting at $(i,j)$ in the positive directions, modulo $L$. Take
$$
H_D=\sum_s (1-A_s)/2+\sum_f (1-B_f)/2,
$$
with four-edge star $X$ checks and four-edge face $Z$ checks. A product of stars is trivial only for the empty or full set by connectivity. The dual statement holds for the faces. Thus the $2L^2-2$ independent checks leave a four-dimensional ground space. Excitations of either kind have even parity.

Fix these four physical representatives, each called $R$ in turn.

| Representative | Ordered support | Crossing string through the indicated edge |
|---|---|---|
| $Z_1$ | $h_{i,0}$ varying $i$ | $X$ on $h_{i,j}$ varying $j$ |
| $X_1$ | $h_{0,j}$ varying $j$ | $Z$ on $h_{i,j}$ varying $i$ |
| $Z_2$ | $v_{0,j}$ varying $j$ | $X$ on $v_{i,j}$ varying $i$ |
| $X_2$ | $v_{i,0}$ varying $i$ | $Z$ on $v_{i,j}$ varying $j$ |

The representatives commute with the checks and have the two-qubit Pauli relations by intersection parity. They therefore generate the full logical algebra. Parallel translations are equivalent on the code since their products are check products on strips. In particular each nontrivial logical Pauli anticommutes with all $L$ disjoint translates of at least one representative, proving the distance assertion. A strict nonempty initial segment of a crossing string in cyclic order has exactly two violated checks starting from the ground. On a general syndrome it toggles exactly the two endpoint check values. A completed crossing string anticommutes with exactly the indicated representative, at one edge.

Attach one separate open chain of $L$ two-qubit registers to each ordered support, indexing the edges from 1 through $L$. At crossings keep the chains distinct. Consecutive registers are geometrically adjacent even for dual strings. The number per unit cell is bounded. If a regular array is desired, unused slots may be filled by independent thermalized spins with unique product ground state. They play no role below.

## 3. A controller

Each letter represents two computational bits $(x_i,y_i)$ with labels
$0=00,\ b=01,\ 1=10,\ m=11$. Use $x_0=1$ only in the kinetic rules and $x_{L+1}=0$ as the pinned right boundary. For one chain set
$$
E(s)=\sum_{i=1}^L\big[y_i+(x_i\mathbin{\mathrm{xor}}x_{i+1})\big].
$$
These are precisely the violation projectors $(I-S)/2$ for $S=Z_{y_i}$, $Z_{x_i}Z_{x_{i+1}}$ for $i<L$ and $Z_{x_L}$ at the end. Their common ground state is the unique zero word. Add all four such diagonal stabilizer Hamiltonians to $H_D$. The controller stabilizers fix every controller qubit in the ground state, so they add no logical qubits or shorter logical representatives. There is no data-controller energy term. The coupling to the bath depends on the local letters.

Use the following reversible pairs, with separate independent channels for separate rules.

1. $0\leftrightarrow b$ everywhere.
2. $0\leftrightarrow 1$ if $x_{i-1}=1$ and $x_{i+1}=0$.
3. $1\leftrightarrow m$ at $L$.
4. $b\leftrightarrow m$ and $1\leftrightarrow m$ if a neighboring register is marked $m$.

Also dephase in the individual letter bases. The graph is connected. One mark can spread to the all-marked word, converting an adjacent zero via $0\to b\to m$. Each exchange in the list flips one bit. With no mark, clear decorations and extend the rightmost one to the end, starting from the left boundary if needed. Rule 3 then supplies a mark. All steps are reversible.

Call gate $i$ open precisely when
$$
s_i=m\quad\text{or}\quad(x_{i-1}=0,\ x_i=1)
\quad\text{or}\quad (i=L,\ x_L=1).
$$
Consequently a chain with all gates shut belongs to
$$
K=\{1^k w:\ 0\le k<L,\ w\in\{0,b\}^{L-k}\}.
$$
Within $K$, apart from decorations, rule 2 can only advance or retract the front of the initial ones. The **only exit** is
$$
1^{L-1}0\longrightarrow F=1^L.
\tag{2}
$$
It has zero energy change. No mark can first arise inside $K$.

For each data edge include an $X$ and a $Z$ bath operator. If it anticommutes with one of our fixed representatives, multiply it by the open-gate projector of that chain at this edge. Every such Pauli encounters at most one condition, even where two chains coincide. All other edge operators are unconditional. Thus the bulk continues to undergo thermal errors during storage.

## 4. Davies dynamics and irreducibility

Each letter-pair operator is the Hermitian exchange of those two letters times the specified local condition. Take all couplings of fixed unit strength in microscopic time units. For each Hermitian operator $S$ above use Bohr components
$$
S_\Delta=\sum_{e} P_{e+\Delta} S P_e,\qquad
c(\Delta)=\min(1,e^{-\beta\Delta}),
$$
where $P_e$ is the spectral projection of the full Hamiltonian. Use the Lindblad dissipators of $\sqrt{c(\Delta)} S_\Delta$ with the Hamiltonian evolution. One may set the Lamb shift to zero. The adjoint pair $S_{-\Delta}=S_\Delta^\dagger$ and $c(\Delta)/c(-\Delta)=e^{-\beta\Delta}$ give Davies balance and the Gibbs state. Only finitely many local energy differences occur, independent of $L$. The rates need only be specified at those frequencies. All components are local because terms of the commuting Hamiltonian disjoint from the exchange or flip cancel in the energy difference. Each allowed jump rate is at least a positive constant depending only on $\beta$.

For completeness let $A$ be an imaginary-axis eigenoperator of the Heisenberg generator $G$. In the faithful Gibbs state, the expectation of
$$
G(A^\dagger A)-G(A^\dagger)A-A^\dagger G(A)
=\sum_J [J,A]^\dagger[J,A]
$$
vanishes by stationarity and the imaginary eigenvalue, with $J$ the rate-weighted jumps. Thus $A$ commutes with every component and hence the original operators. The letter dephasings make it block diagonal in the words. Connectivity forces the same data operator in every block. Some word enables each data flip, so this operator commutes with every single-edge $X,Z$ and is scalar. Finite-dimensional boundedness of the unital semigroup excludes peripheral Jordan growth. This proves relaxation to the unique Gibbs state, including on coherences.

## 5. Barrier and exact error process

**Two different path sets.** The usual single-site Pauli barrier is 2. Without the gate restriction, one may grow a crossing string leaving all controllers at zero. Its strict nonempty prefixes have two endpoint violations. Conversely at the first nonidentity data step from the data ground space at least two checks are violated, and control energies are nonnegative. Controller-only steps cannot implement a logical operation. The barrier 3 below is instead minimized over the bath's allowed gated steps. The extra unit is the controller's cost of authorizing a crossing of a chosen representative. The barrier difference alone cannot account for exponential storage. The entropic bottleneck is the exit through (2) from the many decorated controller words. Section 8 changes this bottleneck at fixed Hamiltonian and fixed gated barrier.

Starting with an arbitrary encoded state and the four zero words, the noise is an exact classical mixture of word configurations and data Pauli errors modulo phases and stabilizers. Indeed each branch has a definite syndrome and energy. A component either vanishes or takes the entire branch to its new syndrome and word, with no dependence on the logical input. Its squared jump operator on the branch is zero or scalar, as is the Hamiltonian. This proves the mixture claim by the jump expansion, including for a reference system. The four controller processes are autonomous, with the rates just specified.

Write $\mathcal P$ for the Pauli group modulo phases and the stabilizer subgroup, with phases removed first. The lifted process on $\mathcal P$ and the words is reversible for
$$
\pi(P,s_1,\ldots,s_4)\ \propto\
\exp[-\beta(E_D(P)+\textstyle\sum_\ell E(s_\ell))].
\tag{3}
$$
Here $E_D(P)$ counts violated checks. This is a distribution on error labels, not a count of independent physical states. Reverse steps have the required rate ratio. It is connected since one can prepare words allowing any desired flip and restore them.

To implement a nontrivial logical, grow one front from zero to $F$ without decoration, apply the crossing string at gate $L$ and undo the front. Peak energy is $1+2=3$. Conversely any nontrivial returning Pauli anticommutes with some $R$. At least one of its data steps anticommutes with $R$, requiring an open gate and hence controller energy at least one. On one side of that step there are at least two violated checks, since a single edge toggles a pair and parity is even. This proves equality for the allowed elementary steps. Even if only an upper bound on the least barrier is desired, the displayed path suffices.

## 6. Survival from the actual ground state

Until any controller first exits $K$, every accumulated error commutes with the four **fixed physical** representatives. There is a single decoder valid simultaneously for all such errors. By the two Pauli pairs the full data Hilbert space factors as two qubits times a multiplicity space, with the representatives acting as standard Paulis on the first factor. Equivalently choose a basis of the simultaneous $+1$ space of the two $Z$'s and transport by the two $X$'s. The code uses one multiplicity vector. Trace out the multiplicity and controllers. Every safe branch is decoded exactly. The diamond error is at most twice the probability of any exit.

Put $u=e^{-\beta}$, $z=1+u$. Suppress (2) to form the reflected process on $K$. Its stationary weights are $u^{E(s)}$ divided by
$$
Z_K=z^L+u\sum_{k=1}^{L-1}z^{L-k}=2z^L-z,\qquad z^L\le Z_K\le 2z^L.
$$
Indeed a word with prefix length $k$ in $K$ has energy $\# b+{\bf1}_{k>0}$, and $F$ has energy one. The equilibrium attempted exit rate is $u/Z_K$. The initial zero word is atypical, so an equilibrium flux estimate alone would not suffice.

Set $t_0=3\log L$, $r=\lceil16\log L\rceil<L$ for large $L$. Front advances have total rate at most one. The probability of reaching length $r$ by $t_0$ is bounded by $\Pr(\mathrm{Poisson}(t_0)\ge r)=o(1)$. On the complementary event the suffix $r+1,\dots,L$ simply evolves as independent $0\leftrightarrow b$ chains with rates $u,1$ from zero. This independence also holds after restricting to the event. Until the front reaches $r$, no suffix bit can become one and no suffix letter affects the relevant prefix rates, as rules see only the zero bit there. Construct the suffix with independent clocks.

At $t_0$ the ratio of each suffix probability to its stationary probability is at most $1+e^{-(1+u)t_0}$, by the two-state formula. The joint ratio is at most $e$. Bound each prefix probability by one. The energy outside the suffix decoration count is at most $r+1$. Thus the subprobability on the good event is bounded pointwise by the reflected stationary law times
$$
M_L=e Z_K z^{-(L-r)}u^{-(r+1)}\le \operatorname{poly}_\beta(L).
$$
This domination persists under reflected evolution. By integrating the attempted-exit intensity, the probability of exit by $t\ge t_0$ for one chain is at most
$$
o(1)+M_L t\,u/Z_K.
$$
The union bound over four chains proves vanishing recovery error through $t=\exp[(\log z-\eta)L]$ for every $0<\eta<\log z$.


## 7. Matching loss of recoverability

We need only control equilibration **along logical fibers**. Slow modes of the rest of the chain do not have to equilibrate. For each $R$ let $T$ multiply the error class by its crossing logical. This is an involution independent of the crossing site modulo checks. It preserves (3) and commutes with the classical generator $Q$ since data rates depend only on the syndrome and controller gates. Write
$$
\mathcal E(f,f)=\tfrac12\sum_{y,y'}\pi(y)Q(y,y')|f(y')-f(y)|^2.
$$

**Comparison.** For each of the four $T$,
$$
\sum_y\pi(y)|f(Ty)-f(y)|^2
\le C_\beta (L+1)^6 z^L\mathcal E(f,f).
\tag{4}
$$

Construct a path from each $y$ to $Ty$. If the appropriate controller has an open gate, choose the first such site. Otherwise the controller is in $K$. Grow its initial ones to $F$, erasing a decoration immediately before each advance if necessary, and use site $L$. Traverse the indicated crossing string in the fixed cyclic order, then reverse any controller preparation. No other gate is needed along this string. Length is at most $5L$.

Here are explicit congestion bounds. Fix a directed edge $v\to v'$ and count starts $y$ using it, with multiplicity. All other controllers are determined. Compare weights to $\pi(v)$.

* During a data string fix the chosen site and step, at most $L^2$ possibilities. The initial data label is determined by undoing the partial string, changing energy by at most two. Without preparation the controller is unchanged. With preparation the current controller is $F$ and the summed ratio of possible initial controller weights to its weight is at most $Z_K/u$.
* On a preparation or restoration edge the initial data label equals the present one or its translate by $T$, respectively, so has the same energy. Fix the phase, original prefix length $k$, current site $j$ and whether the substep concerns a decoration or the advance. There are at most $4(L+1)^2$ choices. The initial letters through $k$ and strictly after $j$ are determined. The only potentially forgotten decoration choices are on $k+1,\ldots,j$. In this interval the current word has at most one decoration, at $j$. Its domain-wall contribution on the whole chain is at most one, since the current ones still form a prefix. Summing weight ratios over initial choices therefore costs at most
  $$
  u^{-2}\sum_{S\subseteq\{k+1,\ldots,j\}} u^{|S|}
  =u^{-2}z^{j-k}.
  $$
  This bound also holds during restoration, when letters strictly to the right have already been restored.

For fixed choices a path contributes at most once. The sum of start weights is thus bounded by $\pi(v)$ times $C_\beta (L+1)^3 z^L$. Each used edge has rate bounded below independent of $L$. Applying Cauchy–Schwarz to the path differences, summing and allowing slack in the polynomial gives (4).

For $Tf=-f$ the left side of (4) equals $4\|f\|_{2,\pi}^2$. By reversibility and commutation, the odd part of any density with respect to $\pi$ contracts in $L^2(\pi)$ at rate at least $4/[C_\beta(L+1)^6 z^L]$. This follows directly by differentiating its squared norm. For a point start that norm before squaring is at most $\exp[O_\beta(L^2)]$, since log state count and maximum energy are $O(L^2)$. At
$$
t=\exp[(\log z+\eta)L],\qquad \eta>0,
$$
the odd part tends to zero even in $L^2(\pi)$, hence in $L^1(\pi)$. Applying this to all four commuting translations and telescoping the four averaging projections $(I+T)/2$, the error distribution is $o(1)$ in $\ell^1$ from its logical group average.

For a fixed error label, averaging over its 16 logical translates first applies a complete logical Pauli twirl to the input and then the fixed error. This discards the input, including correlations with a reference. Thus the actual storage channel on encoded inputs is within $o(1)$ in diamond norm of a constant-output channel. Postprocessing cannot undo this. For two orthogonal input states, their trace norm distance is two, so the worst-case reconstruction error is at least $1-o(1)$. This proves (1).

## 8. A control experiment and a boundary of the result

Keep all qubits, the same Hamiltonian and temperature. Change rule 1 to allow $0\leftrightarrow b$ only beside a mark, allow $b\leftrightarrow m$ unconditionally and let $b$ itself also open its gate. Keep the other rules. A mark can still spread via $0\to b\to m$, any decoration can become a mark, and a binary word can always grow its rightmost one to the end (or grow from the left boundary). The graph remains connected. The all-shut words are now exactly $1^k0^{L-k}$ for $k<L$ with the same unique exit (2). The entire cost-three logical path is unchanged, as is the lower bound of three.

There is also a direct timing check. Before the first exit the new prefix length is a birth-death walk with upward rate $u$ at zero and unit rates in both directions at $1,\dots,L-1$, stopped upon reaching $L$. If $a_j$ is the mean time to absorption from $j$, then $a_L=0$, $a_0-a_1=1/u$ and $a_j-a_{j+1}=1+a_{j-1}-a_j$. Thus $a_0=L/u+L(L-1)/2$. The stopped squared length has drift at most 2, so the exit probability by $t$ is at most $2t/L^2$ for each controller. The same decoder gives error at most $16t/L^2$.

In the congestion proof there is now just one assignment of the forgotten letters. Use $z=1$ and $Z_K=1+(L-1)u$ there. The logical upper bound becomes polynomial, for example the odd parts vanish by time $(L+1)^9$ at fixed temperature. Thus the decoration entropy has an identifiable asymptotic effect with the same prescribed path and barrier.

A different change, adding both unconstrained single-edge Pauli channels everywhere at a fixed positive strength, bypasses the gates. Then (4) follows using a fixed crossing string directly, with only $L$ steps, multiplicity at most $L$ and weight ratio at most $e^{2\beta}$. The exponential conclusion is lost. This is why the scope of the noise assumption matters. With independent unconditioned single-qubit $X$ and $Z$ data couplings alone the same direct-string comparison works on the data error process, with the controllers decoupled. This is the relevant distinction for the Pauli model discussed by [Brown et al., around Eqs. (24)–(25)](https://arxiv.org/abs/1411.6643). The controlled construction gives only a partial answer to PC-5559.
