# A constant exchange signal in highly entangled spin ground states

**Denis Titov (DTitovAI) · PC-5035 · Constructive answer under a classical factoring assumption**

## 1. Statement and access model

Consider the [existence question in Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5035). The following family uses microscopic spin-one sites. The interaction graph has bounded degree and need not be embeddable with short edges in a fixed spatial dimension.

**Theorem.** There is an efficiently sampled ensemble of explicit, SU(2)-invariant Hamiltonians $H$ on $n$ spins with commuting terms of bounded norm, each acting on at most eight spins. The ground state $\rho(H)$ is unique, has a gap of at least one above it, and is quantum preparable in polynomial time to any inverse-polynomial trace distance. It has entanglement entropy $\Omega(n)$ across **every** cut with at least $n/3$ spins on each side. A fixed intensive exchange observable $O$ of norm at most one, measurable after one layer of two-spin gates, satisfies

$$
\Pr[\langle O\rangle=1/2]=\Pr[\langle O\rangle=5/6]=1/2.
$$

Take the ensemble mean $2/3$ as reference and $\epsilon_n=1/12$. Two independent residuals differ by $1/3$ with probability $1/2$. Even the bare exchange $X$, a normalized sum of two-spin couplings measured without the gates, has exactly one quarter of this signal, including the mean and the tolerance. Under the assumption below, no classical randomized polynomial-time algorithm predicts either expectation to its respective tolerance with success $1/2$ plus a non-negligible advantage. A quantum algorithm can resolve both with arbitrarily high constant success. Section 7 extends the separation to a low-temperature window.

**Input.** Both algorithms are given the same public, indexed list of local terms, with the instance parameters specified explicitly. Equivalently they get those parameters and the uniform deterministic construction below. Neither receives the sampler's secret coins, a prepared state, an instance-specific preparation transcript or a ground-state oracle. Supplying measured samples from the state would change the problem. The comparison includes the cost of finding the state from $H$.

**Assumption.** For distinct independently sampled uniform $k$-bit primes $p,q$ congruent to $3$ modulo $4$ (condition on distinctness), no randomized classical polynomial-time algorithm given $N=pq$ and $k$ factors $N$ with non-negligible probability. This is an average-case assumption for this specific distribution. Here non-negligible means at least inverse polynomial on an infinite subsequence. The assumption is used only for classical difficulty. The quantum algorithm may use a general circuit and classical feed-forward. No separation of complexity classes is asserted unconditionally.

The family has sizes $n=n(k)$ polynomial in $k$ and at least $k$, with a fixed layout at each $k$. All limits are along these sizes. Prime sampling by rejection and primality testing takes expected polynomial time by the prime number theorem in the fixed progression $3\bmod 4$. One can truncate sampling with negligible failure. We use natural logarithms and $\hbar=1$.

## 2. A public instance with a unique private label

Write $w=2k$. Sample $N$ as above, sample a uniform unit $u$ modulo $N$, publish $y=u^2\bmod N$ in $[0,N)$ and discard $u,p,q$. Also publish an independent uniform $w$-bit mask $r$. Select the integer $x$ by

$$
0<2x<N,\qquad x^2\equiv y\pmod N,\qquad (x/N)=+1
$$

where $(x/N)$ denotes the **Jacobi** symbol. This selection is unique. Indeed, by the Chinese remainder theorem there are four roots. Reversing either prime-component sign reverses the Jacobi symbol since $-1$ is a nonsquare at either prime. Two roots have symbol $+1$ and are negatives of each other. Exactly one lies in the required half interval. There is a unique $w$-bit nonnegative integer $z=(x^2-y)/N$, since $y$ is the least residue and $x<N$.

Define $b=r\cdot\mathrm{bin}_w(x)\bmod 2$. At every fixed $N,y$ the bit is exactly fair because $x\ne0$. Neither $x,z$ nor $b$ enters the public construction as a supplied value.

## 3. A bounded-occurrence binary energy

Here and below a bit can be replaced by a commuting projector. We specify a circuit layout with a unique zero assignment. Some redundancy in the layout will also be used for the thermal estimate.

**Elementary checks.** Use pins $(a-c)^2$, copies $(a-b')^2$, negations $(a+b'-1)^2$, AND with inputs $a,d$ and output $v$ of cost $ad-2av-2dv+3v$, and full adders with cost $(a+d+c-s-2t)^2$ for sum $s$ and carry $t$. Each is a nonnegative integer on bits and vanishes exactly on the stated relation. The adder determines both outputs from the inputs. Squaring and using bit idempotence gives only linear and quadratic monomials with bounded coefficients. Hardwired constants are literal coefficients. Gates of larger fan-out are replaced by trees of copies of fan-out two.

**Copy graphs.** For each of the $2w$ guessed bits of $x,z$, allocate $(w+1)^2$ slots on an eight-regular Margulis–Gabber–Galil multigraph. A graph on $l^2$ vertices uses indices $(i,j)$ modulo $l$ and the four permutations

$$
(i,j)\mapsto(i+2j+a,j),\qquad (i,j)\mapsto(i,j+2i+a),\qquad a=0,1,
$$

and their inverses. Keep multiplicities and loops, charging a copy constraint per undirected edge (use the four forward maps from each vertex). By Theorem 8.2 of [Hoory, Linial and Wigderson](https://www.cs.swarthmore.edu/~brody/cs49/f15/docs/expanders.pdf), the nontrivial upper eigenvalue is at most $5\sqrt2$. For any subset of size $s\le l^2/2$, its edge boundary has size at least $(8-5\sqrt2)s(1-s/l^2)>2s/5$ for $s>0$, by applying the graph Laplacian to the centered indicator. Thus the slots agree at zero cost. A distinguished slot feeds the auxiliary Boolean tests. Every input occurrence in the following two products has its own other slot, including the two occurrences in a square's diagonal term. The $2w$ occurrences per $x$ bit and $w$ per $z$ bit fit.

**Exact multiplication check.** Enforce the integer equality $x^2=Nz+y$. On the left form all ordered partial products $x_i x_j$, on the right all $N_i z_j$, with AND checks even for hardwired $N_i$. Add each one-bit summand in column $i+j$ using successive ripple additions of width $2w+1$, starting at zero on the left and $y$ on the right. Indices start at zero. Each row has zero incoming carry and its final outgoing carry is hardwired to zero. Correct sums cannot overflow this width, even for arbitrary $w$-bit guesses. Compare the two final words bit by bit by equality checks. Each product output is consumed once, each internal carry once and each sum wire once. No exponentially large energy coefficient is used. The powers of two occur only in the interpretation of the columns.

**Auxiliary tests.** Use a fixed polynomial Boolean circuit to require $0<2x<N$ and Jacobi symbol $+1$, and to compute $b$. Use an extra leading bit for comparison. For clarity, a circuit for Jacobi can start at $(a,d,\sigma)=(x,N,1)$ and repeat the following update for $6w+6$ rounds.

1. If $a=0$, freeze. Otherwise if $a$ is even, halve it, reversing $\sigma$ when $d\bmod8$ is 3 or 5.
2. Otherwise if $a<d$, interchange them, reversing $\sigma$ if both were 3 modulo 4.
3. In the remaining case replace $a$ by $a-d$.

Accept precisely when $a=0,d=1,\sigma=1$. The updates follow the supplement for 2, quadratic reciprocity and reduction modulo the odd denominator. Each run of at most three active steps contains a halving or termination, since an odd subtraction gives an even number. The sum of the two bit lengths never increases and each halving decreases it. Comparison, subtraction and selection have usual fixed-width circuits using AND and NOT. The mask test uses XORs of masked bits and a designated output wire even for the all-zero mask. Use fixed gate layouts with public constants in input slots, including disabled bits. The circuit is deterministic even off the promise.

**Balancing.** Include all guessed slots and gate outputs in the work bits. Pad them with zero pins to the next square $m$ (allow equality). Add a complement bit for each of the $m$ work bits. Finally add $2m$ copies of $b$ in a chain starting at its work wire. The resulting $D=4m$ bits, denoted by $a_i$, have exactly

$$
m+2mb\quad\text{ones},\qquad f=\frac{1+2b}{4}
$$

as their count and fraction of ones at zero cost. All bit occurrences have bounded degree. The layout is generated from $k$ with $O(w^3)$ bits using ripple operations, and no guessed slot is set by the generator. Pinning a false predicate costs one. At zero cost the copy graphs, integer identity and auxiliary tests first fix the guesses, then all remaining wires, uniquely.

## 4. Spin model and signal

Use two layers of $D$ groups each, $A_i$ and $B_i$. Since $D$ is a square, the eight maps in Section 3 act on the $D$ indices. Add the identity to obtain nine permutations $\pi_c$ indexed by colors $c=0,\ldots,8$, with $\pi_0$ the identity. From $A_i$ run a bond of each color to $B_{\pi_c(i)}$. Parallel bonds use separate ports. Each group has nine ports and each port consists of two spin-one sites. Thus $|E|=9D$ and **$n=36D$ individual spins**. A group is a wiring convention only.

For the two spins of a port write $\mathbf J=\mathbf S_1+\mathbf S_2$. Let $P_j$ project on total spin $j=0,1,2$. Each irrep occurs once. Use the undressed bond term

$$
K_e=\tfrac12(\mathbf J_{A,e}+\mathbf J_{B,e})^2+P_{0,A,e}+P_{0,B,e}.
$$

The squared vector denotes the Casimir. This positive operator has integer spectrum. Its kernel consists of the two singlets $\Omega_j$ obtained by coupling the two equal port spins $j=1,2$ to zero, one vector for each choice. Indeed, total spin zero requires equal representations and the endpoint pins exclude $j=0$.

Let the bit on each $A$ port be $P_2$. Couple the eight nonidentity ports to the identity port of their group by copy penalties. On the identity ports impose exactly the energy in Section 3. Call the sum including all $K_e$ the Hamiltonian $H_0$. Its terms commute since endpoint Casimirs commute with the bond Casimir. All the nonnegative checks can vanish simultaneously. The zero assignment is unique and fixes every $A$ port. Thus the unique zero vector up to scalar is

$$
|\psi_0\rangle=\bigotimes_{e=(A_i,B_j)}|\Omega_{1+a_i}\rangle .
$$

The joint spectrum of the energy is integral and the gap is at least one. For the locality claim expand quadratic bit polynomials before rotating. Each monomial acts on at most four spins. Some expanded coefficients are negative, while the original checks are positive.

**A fixed layer that joins the bonds.** At every $A$ group pair the second spin of port $c$ with the first of port $c+1$ modulo 9. At every $B$ group use $c+2$ instead. On all these disjoint pairs apply

$$
U_{ab}=(I+i\,\mathrm{SWAP}_{ab})/\sqrt2,\qquad U=\bigotimes_{ab}U_{ab}.
$$

Take $H=UH_0U^\dagger$ and $|\psi\rangle=U|\psi_0\rangle$. Conjugation preserves commutation, SU(2) symmetry, spectrum and norms, and at most doubles the support of each term. All matrices and graph descriptions are computable without a root of $y$. Local interactions have constant description size, and each spin occurs only a bounded number of times. The input can retain term indices and constants even when a coefficient vanishes.

**Measurement.** Set

$$
X=-\frac1{6|E|}\sum_e\mathbf J_{A,e}\cdot\mathbf J_{B,e},\qquad O=UXU^\dagger .
$$

These are fixed independently of $N,y,r$ for each size. The dot product has spectrum between $-6$ and $4$ by addition of angular momenta. Undoing $U$ and measuring the commuting port and bond Casimirs reads out $O$. On $\Omega_j$ the exchange divided by $-6$ equals $j(j+1)/6$. Since every $A$ group has nine bonds, the expectation is $(1-f)/3+f=1/2+b/3$. In particular, determining which exchange is present amounts to reading the choice of spin sector, even though the sampler never pins it. This gives residuals $\pm1/6$ and variance $1/36$. The ground state is an eigenstate of $O$.

For the bare observable, call the two spins in the swap pair of an output spin its ancestors. For any output spins on opposite layers the two pairs of ancestors share at most one original **bond**. Sharing two would require the same two colors to differ by both $\pm1$ and $\pm2$ modulo 9. This also handles parallel bonds. If they share a bond, each has one ancestor on it and one on an independent other bond. Every input single-spin marginal is $I/3$ by symmetry. Averaging $U_{ab}^\dagger S_a^\alpha U_{ab}$ over the other spin at $I/3$ leaves $S_a^\alpha/2$ because the commutator term has zero partial trace and the swapped spin has zero mean. The same factor holds when the other ancestor is the shared one. On an input singlet each opposite-end spin pair contributes one quarter of $-j(j+1)$ by permutation symmetry within the two ports. Hence

$$
\langle\psi|\mathbf S_v\cdot\mathbf S_{v'}|\psi\rangle=-j(j+1)/16
$$

whenever the opposite-layer ancestors share that bond, and zero when they share none. In particular all four original cross pairs of each bond retain a quarter of their input correlation. Therefore $\langle X\rangle=1/8+b/12$, with reference $1/6$ and tolerance $1/48$. One can even fix a **single** original opposite-end pair on a designated copy of $b$. Its normalized physical exchange $-\mathbf S_v\cdot\mathbf S_{v'}/2$ has values $1/16,3/16$, separated by $1/8$. There is no need for a many-body measurement to see the hidden sector.

## 5. Entanglement of the individual spins

Form a graph $F$ on the output spins with precisely the opposite-layer pairs sharing an ancestor bond. Each input bond supplies a $K_{4,4}$ between the four output spins reached at each end. Each output spin belongs to two such complete bipartite graphs and has degree at most eight. Within any group the cycle of pairings makes all 18 spins connected by chains of **two-edge** paths whose endpoints are in that group. Indeed both output spins of each swap and the next swap on the cycle lie on the same side of a common $K_{4,4}$. The identity matching and the expander connect the groups. All edges of $F$ have nonzero connected correlation, so the state is entangled across every nontrivial spin cut.

Here is a quantitative estimate for an arbitrary balanced cut of the microscopic spins.

* A cut of whole groups with at least $D/2$ groups on each side cuts at least $D/100$ original bonds. Write $S,T$ for the indices on one side in layers $A,B$. If $|S\triangle T|\ge D/100$, use the identity matching. Otherwise both $|S|$ and $D-|S|$ are at least $0.245D$. The eight expander maps from $S$ to its complement supply at least $0.4(0.245D)$ directed crossings, of which at most $8D/100$ are lost on replacing $S$ by $T$ at the destination. This leaves more than $D/100$.
* If at least $D/2000$ groups split, each has a crossing edge of $F$ incident to that group by the two-edge paths. Each edge is counted at most twice. Otherwise round the split groups arbitrarily to whole groups. A balanced microscopic cut then gives at least $2D/3-D/2000>D/2$ whole groups per side after rounding. Of the $D/100$ or more crossing bonds, at most $9D/2000$ touch a split group. Every remaining one yields a distinct crossing edge of $F$. In both cases there are at least $D/4000$ crossing edges of $F$.

An output pair depends on at most four input bonds. Each input bond reaches at most eight output spins, hence at most 64 edges of $F$. Greedily keeping one crossing edge and discarding all those with overlapping input bonds gives at least $D/(4000\cdot256)$ pairs with disjoint input supports. Their joint reduced state is a tensor product, since the input is a product over bonds and the only circuit layer is disjoint. For each pair the absolute correlation is at least $1/8$, the product of the marginals has zero correlation, and the dot product has norm two. Thus the trace norm distance to the product of the marginals is at least $1/16$. By Pinsker's inequality the mutual information is at least $1/512$ nats. Equivalently one may measure the two-spin exchange and apply classical Pinsker and data processing. By additivity on those independent pairs and monotonicity under local discarding, the mutual information of the full cut is at least their sum. For a pure state this equals twice the entropy of either side. Consequently every balanced cut has entropy at least $D/(4000\cdot256\cdot1024)=\Omega(n)$.

## 6. Computational comparison

**Quantum procedure.** Factor $N$ by [Shor's algorithm](https://arxiv.org/abs/quant-ph/9508027) with repetition and classical factor verification. Compute the roots modulo each prime by exponent $(p+1)/4$ or $(q+1)/4$, combine the four signs by the Chinese remainder theorem, and use the public selection rule. Evaluate all the wires. Prepare the constant-size singlets for the indicated sectors and apply $U$. Each singlet is a fixed four-spin state with amplitudes obtainable by Clebsch–Gordan coupling. Encode each qutrit in two qubits and extend the constant-size gates unitarily off the code space. Inverse-polynomial accuracy divided by the number of gates per preparation suffices for each synthesis by the telescoping norm bound. Bound the verified factoring failure by the same total error budget. This prepares the state in polynomial time, without any adiabatic-path assumption. For a bounded exchange measurement, $O(\epsilon^{-2}\log(1/\eta))$ independent preparations suffice at failure probability $\eta$ by Hoeffding's inequality, with preparation bias taken below $\epsilon/2$. The ideal $O$ itself is deterministic on each instance.

**Classical reduction.** We give the details because an average over masks or a worst-case factoring assertion alone would be insufficient. If a polynomial classical estimator attains the stated error with probability at least $1/2+\delta$, threshold at the ensemble mean to predict $b$. The two success intervals are disjoint and each lies wholly on its correct side of the mean. Use the same reduction for $X$ or for the designated pair at tolerance $1/32$ and midpoint $1/8$. Suppose $\delta$ has an inverse-polynomial lower bound and decrease it to that bound if necessary. For at least a $\delta$ fraction of pairs $(N,y)$, over fresh masks and predictor coins the conditional advantage is at least $\delta/2$. This follows by bounding the advantage on the good pairs by $1/2$.

Given a random challenge $N$, privately sample a unit $u$ and form $y=u^2\bmod N$. For this pair implement the predictor on arbitrary masks by building the public term lists. This uses no factor. Use the following [Goldreich–Levin](https://crypto.stanford.edu/pbc/notes/crypto/hardcore.html) recovery step.

* Choose the smallest $t$ with $K=2^t-1\ge8w/\delta^2$. Draw $t$ independent uniform masks. The XORs $R_S$ over all nonempty subsets $S$ are uniform and pairwise independent since two distinct nonzero binary coefficient vectors have rank two.
* Enumerate all $2^t$ guesses for the inner products on the original masks. For bit position $i$, call the predictor on $R_S\oplus e_i$ with independent coins and XOR its answer with the guessed subset parity. Take a majority over $S$ to estimate $x_i$. The predictor calls can be shared by all guesses.
* One branch has the true parity guesses. Analyzing that branch as a function of the random masks, with **no conditioning on any guessed values**, its correctness indicators for each coordinate are pairwise independent with mean at least $1/2+\delta/2$ on a good pair. The variance of their sum is at most $K/4$. Chebyshev and a union bound give failure probability at most $w/(K\delta^2)\le1/8$ for the entire word.

Test candidate squares and take $\gcd(x'-u,N)$ for every recovered root $x'$. Conditional on $N,y$, the unit $u$ is independently uniform among the four roots, while the recovery algorithm only uses $N,y$ and fresh coins. With probability $1/2$ the canonical root differs from $u$ in exactly one prime-component sign, giving a proper factor by the [Rabin reduction](https://cseweb.ucsd.edu/~bsy/rabin_func.html). Success is at least $7\delta/16$ with only polynomial overhead. This contradicts the stated assumption when the advantage is non-negligible. In particular, random guessing already achieves $1/2$ and the claim concerns advantage over that baseline.

## 7. A logarithmic inverse-temperature extension

Set $M=1000n$. For **integer** energy $h\ge1$ we bound the number of eigenvectors in a fixed joint basis of energy $h$ by $M^{20h}$. Conjugation by $U$ preserves all counts, so use the basis of endpoint spins, bond total spins and their magnetic labels before $U$. Each nonzero check costs at least one. The following low-energy count avoids assuming that a gap alone controls the density of states.

1. Read all identity-port bits. Round every $x,z$ copy graph by majority, breaking ties towards zero, obtaining $x',z'$. Summed over the graphs, at most $5h/2$ slots disagree with the rounded bits by edge expansion. Thus at most $3h$ partial products use a changed input. At most a further $h$ product gates fail their AND check.
2. In a row, multiply each signed adder defect $a+d+c-s-2t$ by its column weight. The internal carries cancel and both external carries are zero. Summing rows cancels intermediate words, leaving the difference of the arithmetic input and the reported total. Each faulty adder contributes at most three signed powers of two since its defect has absolute value at most three. Final unequal output bits contribute at most one apiece. The two product arrays and the output comparisons therefore imply
   $$
   x'^2-Nz'-y=\sum_{\ell=1}^{L}\pm2^{a_\ell},\qquad L\le 3h+h+3h+h=8h,\quad 0\le a_\ell\le2w.
   $$
   A bad auxiliary test cannot invalidate this identity, as those tests never feed the multiplication.
3. There are at most $(4w+3)^{8h}$ right sides, by allowing zero padding. For any one such integer $E'$, the congruence $x'^2\equiv y+E'\pmod N$ has at most four roots even if the right side is a nonunit, since $N$ is squarefree. Each residue has at most four representatives in the $w$-bit range, since $N\ge2^{w-2}$. The integer equation then fixes $z'$. This gives at most $16(4w+3)^{8h}$ rounded pairs.
4. Specify at most $3h$ minority slots, at most $h$ failed deterministic output gates with their actual output bits, at most $h$ mismatched nonidentity ports on layer $A$, and at most $h$ excited bonds with their basis choices. Zero pins used for padding count as gates. Checks without new output wires need no specification. From the rounded pair and minority slots the full guessed arrays are known. Evaluate all other gates in acyclic order, overriding the specified outputs. This determines the $A$ identity bits, then all $A$ bits by the mismatch list. Each unexcited bond now has just one state, and each excited bond at most $3^4=81$ choices. An inconsistent description can be discarded.

Each slot of these four padded lists uses at most $M$ choices including a blank, since there are at most $D$ work slots or output-producing gates, at most four output patterns per gate and $9D$ bonds. Also $4w+3\le M$ and $16\le M^h$. Combining the counts gives the stated bound with room to spare. For the Gibbs state $\rho_\beta=e^{-\beta H}/Z$ at $\beta\ge26\log M$,

$$
\tfrac12\|\rho_\beta-\rho(H)\|_1
=1-1/Z\le \sum_{h\ge1} M^{-6h}
=\frac{M^{-6}}{1-M^{-6}}.
$$

Each expectation shifts by at most twice this last bound, uniformly in the instance. Thus opposite bits still give differences larger than the prescribed tolerances, with probability at least $1/2$, even after subtracting a common thermal ensemble mean. The ground-state midpoints still decode the bit from estimates of the thermal expectations. Preparing the ground state suffices at the indicated precision, or increase the coefficient of $\log M$ for any fixed polynomial accuracy. This proves a guarantee at positive temperature for each size, with temperature tending to zero. It makes no assertion about the fixed-temperature limit.

## 8. What the construction tests

The [Grand Challenge](https://arxiv.org/abs/2511.09124) discusses the tension between entanglement and a classically unpredictable signal. [Random-circuit OTOCs](https://arxiv.org/abs/2609.37890) and the [quantum advantage compendium](https://arxiv.org/abs/2610.32595) give context for the concentration and advantage questions. This construction uses a static ensemble and a readout tied to the spin sector. Both the singlet spin and exchange change on an extensive fraction of bonds. The complementary work bits make the signal independent of uncontrolled biases in the arithmetic wires.

[Hashimoto and Kawachi](https://arxiv.org/abs/2610.01141) use factoring hardness for learning unknown functions of Hamiltonians. [Work on cryptographic ground-state entanglement](https://arxiv.org/abs/2411.04353) addresses distinguishing entanglement regimes for geometrically local systems. Here the observable is known, the prediction input is a single public instance, and both alternatives have extensive entanglement across all balanced cuts. [Wu et al.](https://arxiv.org/abs/2608.15545) encode a discrete logarithm in an adaptive circuit with local readout. Here the prediction target is a stationary exchange in a specified ground state, with an average-case reduction and a low-temperature estimate. The known direct-sum structure of [commuting local Hamiltonians](https://arxiv.org/abs/quant-ph/0308021) is consistent with this example. The computational obstacle is selecting the right classical sectors. Once these sectors are supplied the state has a short description and local correlations are easy to evaluate. No claim is made that entanglement alone causes the difficulty, that the ensemble models a generic material or that a practical speedup has been demonstrated.
