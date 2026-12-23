# Which chemical currents survive spatial coarse graining?

[PC-10401](https://openrsi.foundation/openrsi-physics/commons/p/PC-010401/) · Exact budgets, trajectory noise and stationary dissipation at finite affinity

## 1. What is being recovered?

Fix the microscopic law, the reservoir convention and the proposed physical-space record. Chemical work, medium entropy and total entropy are different targets. For instance the energy change at the endpoints need not be observable. The result below can be applied to each budget or to a vector of them. There is no reservoir-independent list of chemical species that can be inferred from position data alone.

Here is the rule for a fluctuating theory. Compare *pairs of allowed microscopic histories giving the same movie*, including the same retained marks. Additional measurements have to distinguish histories with different budgets. If they do not, the reduced dynamics needs a random term with the **conditional law of the missing budget given the movie**, including its temporal and spatial correlations. In Sections 2–5 we turn this statement into tests on local coefficients, with no enumeration of histories, for particles moving by diffusion with internal reactions. In Section 6 we give a propagation rule. Section 7 gives a coupled example in which a pointwise chemical cycle count misses the entire dissipation.

For precision, let $Y$ denote the proposed record. Space-time budgets can be specified by a countable determining list of observables $B_l$ (time intervals with rational endpoints, spatial test functions, and reservoir components). Use standard Borel path and record spaces, so regular conditional laws exist. For two conditionally independent copies given $Y$,
$$
 E[(f(B_l)-f(B_l'))^2]=2E[\operatorname{Var}(f(B_l)\mid Y)]
$$
with bounded injective $f$, for example $\arctan$. Thus zero for every $l$ is necessary and sufficient for exact determination. This general test applies also to a binned density record and to dynamics outside the diffusion class below. For a specified visible contribution $C(Y)$, equality of the joint law with the original budget is equivalent to sampling the residuals with the conditional joint law of $B-C(Y)$, by disintegration. A sequential construction samples from conditional distributions of successive visible and missing increments given all previously generated increments. A sufficient state for this construction is the conditional microscopic distribution given that joint past for Markov dynamics. A known mean alone requires only a conditional first moment. There is no implication that the noise is white or that a finite local Markov closure always exists.

For dissipated entropy also let $P$ be the stationary path law and $P^R$ its time reversal, with equivalent restrictions to finite times, observed through the same map commuting with reversal. Put $S=\log(dP/dP^R)$ in units of Boltzmann's constant. Then
$$
 S_Y=-\log E_P[e^{-S}\mid Y],\qquad
 L_T=E_P[S-S_Y]=E_P\,D_{\rm KL}(P(\cdot\mid Y)\Vert P^R(\cdot\mid Y)).
 \tag{1}
$$
This follows by projection of densities and the chain rule. The loss is zero precisely when $S$ is determined by the movie. In particular the dissipation of the marginal dynamics, the physical mean, and the law of physical heat recovered with extra marks must be distinguished.

### An observation design independent of the type of microscopic dynamics

Local detailed balance alone specifies neither a noise model nor the resolution of the observer. The following construction makes the first test operational as a limiting test **using unconditional microscopic averages**, even for an interacting spatial field with no finite internal graph. It also specifies a minimum number in a common class of reductions. It needs the physical law (or expectations under it), including the marks of each fuel pathway. The visible law alone is insufficient, as Section 7 proves.

For each proposed observation collect all its recorded spatial and temporal tests in a countable sequence. Let $\mathcal P_m$ be increasing finite partitions generating that record, for example quantize the first $m$ real coordinates at step $2^{-m}$ with outer saturation levels $\pm 2^m$. Take a finite vector $B$ of almost surely finite real target integrals. Define $w=(1+\|B\|^2)^{-1}$ and compute
$$
 K_m=E[wBB^T]-\sum_{C\in\mathcal P_m,\ P(C)>0}
 \frac{E[\mathbf1_C wB]E[\mathbf1_C wB]^T}{E[\mathbf1_C w]} .
$$
All inputs are bounded. These matrices decrease in positive-semidefinite order to a matrix $K$. In fact $v^TK_m v$ is the least weighted squared error for estimating $v^TB$ by a cell function. Under the equivalent probability with density $w/Ew$, the target is square integrable. The union of the cell subspaces is dense in the square-integrable record functions, by simple function approximation on a generating algebra. Orthogonal projection proves convergence and shows that $\ker K$ is precisely the space of combinations already determined. Thus one can evaluate the information deficit before choosing sensors, including for non-Gaussian or unbounded marks. For nested lists of targets the null-space tests are consistent on old combinations since they express measurability under equivalent probabilities.

For exact field recovery use every finite prefix of the spatial tests. The ranks give the dimension of the span of the target variables modulo the visible functions, by taking the supremum over prefixes. A basis is obtained by keeping a target whenever its addition raises this rank. Each original test is a finite constant linear combination of the retained ones plus a visible function. The converse follows from the decoder argument in Section 5. An infinite rank excludes any finite list of scalar additive coordinates under this decoder convention. A whole scalar *field* may itself encode infinitely many such coordinates. For physical sensors restricted to a menu, recompute $K$ with each candidate set included in the record. Rank zero tests even nonlinear recovery. These are exact tests with no asserted finite stopping time in general.

When replacing a missing budget by fluctuations, for each rational rectangle $A$ in the increment variables use the unconditional cell probabilities $P(C,B\in A)/P(C)$. As $m$ grows these converge almost surely to the required probabilities by bounded conditional-expectation convergence. On the countable determining class the limits specify the joint kernel up to null sets. The same construction applied to successive **prefixes** and both visible and retained increments gives an adapted law on any sampling grid, by induction on its successive conditional factors. Consistency across grids follows from equality with the microscopic finite-dimensional laws. It does not justify independently sampling each increment conditional only on the visible past. If only the expected steady power is required, sum the actual mean marked current costs per unit time. A single known scalar mean can always be supplied as a constant, which explains why a minimum field count for a mean without a fidelity convention would be vacuous.

## 2. Spatial reaction model

Let $X$ be the joint positions of any finite number of particles on a periodic box, recorded continuously. Include further observed even diffusion coordinates if desired. In internal configuration $i$ in a finite set,
$$
 dX=b_i(X)\,dt+\sqrt{2D}\,dW,\qquad D>0
$$
with constant symmetric positive definite matrix $D$. Distinct chemical channels $e:i\to j$ have smooth strictly positive rates $k_e(X)$ on a fixed connected graph with reverse channels $\bar e$. They leave $X$ continuous. Parallel channels are distinguished. The drift and all coefficients below are smooth and periodic. Interactions may depend on the entire configuration. Assume an everywhere positive smooth stationary density $\pi_i(x)$, normalized over all configurations. All microscopic variables in this model are even. A recorded jump changes the observed block $c(i)$ or gives an extra public label, possibly both. Its label includes the two blocks and has a definite reverse. Other jumps are silent and stay in their block. Recording a reaction at the particle's instantaneous location can be implemented by retaining the particle and channel class at each recorded event. This section assumes fixed labels. Coarser binning that changes the equivalence relation with $x$ is covered by Section 1, without claiming the same finite graph test.

In a time window $[0,T]$ write the budget as
$$
 B=H_{i_T}(X_T)-H_{i_0}(X_0)+
 \int_0^T F_{i_t}(X_t)\circ dX_t+\sum_{\text{events }e} a_e(X_t).
 \tag{2}
$$
Use Stratonovich integration on continuous pieces, $a_{\bar e}=-a_e$. Components may be tested separately. For total entropy $H_i=-\log\pi_i$, $F_i=D^{-1}b_i$ and $a_e=\log(k_e/k_{\bar e})$. Indeed a zero-drift Brownian reference and the ordered jump-time density give the forward weights. In the drift likelihood the terms involving the divergence and squared drift are unchanged in reverse and the Stratonovich line integral changes sign. The holding integrals cancel and the jump products give the stated log ratios. This uses the physical local detailed balance convention on every resolved channel, not log ratios after summing channels. For chemical work alone put $F=0,H=0$ and use the actual fuel increments. For example in isothermal units $a_e=w_e-(U_j-U_i)$ and $F_i=-\nabla U_i+f_i$ give the medium entropy $\sum w_e+\int f_i\circ dX-\Delta U$. This identity fixes the signs.

The associated physical-space fields include $\rho_\alpha=\sum_p {\bf1}_{i_p=\alpha}\delta_{X_p}$, the transport currents obtained by weighting $\circ dX_p$ with the same point masses, and the reaction counting measures $N_e$ at the actual reaction locations. Here $p$ indexes particles and $i_p$ is a local conformation. For a local transition $\alpha\to\gamma$, testing against $\psi$ gives the source $(\mathbf1_{\gamma=\nu}-\mathbf1_{\alpha=\nu})\psi(X_p)$ for $\rho_\nu$ and transport $\nabla\psi(X_p)\circ dX_p$ while in $\nu$, by the chain rule. Sum stoichiometric changes for multi-site events. Physical chemical input is $\sum_e w_e N_e$ using directed counts. Heat in a subvolume also requires its energy flux through the boundary. A force depending on unrecorded neighbors cannot simply be evaluated at a mean density. It belongs in the conditional calculation. Labelled positions can themselves be written as one spatial delta field per particle. The graph results use this spatial resolution.

## 3. Exact test on the microscopic coefficients

Form a finite graph with vertices $v=(i,j)$ such that $c(i)=c(j)$. Attach the one-form $G_v=F_i-F_j$. Edges are

* a silent jump in either coordinate alone,
* any two simultaneous jumps with identical public label, one in each coordinate.

An edge $v\to v'$ has weight $A_{vv'}=a_e-a_f$, using zero for a coordinate that stays still and retaining parallel edges. The synchronization is conditional on the same visible record. It does not assert that independent unconditional paths jump simultaneously. Edges are reversible. Write $H_v=H_i-H_j$.

**Theorem 1.** At any fixed $T>0$, the following tests are necessary and sufficient.

* If initial and final internal configurations are supplied as well as $Y$, use only components meeting the diagonal. Find smooth periodic $\Phi_v(x)$ zero on every diagonal vertex satisfying
$$
 A_{vv'}=\Phi_{v'}-\Phi_v,\qquad G_v=\nabla\Phi_v .\tag{3}
$$
* If neither is supplied, use **every** vertex. Test (3) with $\Phi_v=-H_v$.

To execute the first test grow a tree from a diagonal vertex in each indicated component. Sum edge weights along its paths. Test the other edges, all diagonal values and the gradients of the resulting functions. Only functional identities in position remain. For jump-only chemical marks the potentials must be spatial constants. A reaction can pass every cycle check at fixed position and fail (3).

**Proof.** Subtract (2) on two histories. When (3) holds, the difference is the change of $H_v+\Phi_v$ from initial to final pair. This proves sufficiency in both cases.

For necessity, fix a finite pair walk with prescribed endpoints, diagonal at both ends for the first test. Conditional on any allowed visible word, the two hidden histories may realize any compatible such walk with strictly ordered event times. More precisely, the law used to compare two conditional copies on this stratum is equivalent to Brownian path measure with positive initial density times Lebesgue measure on the ordered simplex of distinct event times. The statement concerns null sets. To see it, take a common driftless Brownian reference. Drifts have bounded likelihood integrands, rates are positive and bounded above and away from zero, and any fixed event sequence has a strictly positive holding and rate density. Condition on the recorded events by summing and integrating these weights. On a compatible stratum the two-copy density is the product of the two weights divided by the finite positive marginal density, with the same endpoints imposed if supplied. The ordering of silent jumps between copies just partitions the integration domain. All comparisons are finite-time ones. Initial stationarity gives full support to each initial pair in a block.

If the cost is determined, its difference therefore vanishes for almost every Brownian path and almost every such time tuple. For each field choose the continuous primitive of its Stratonovich integral along this Brownian path. Then the difference is continuous in the tuple, including limiting coincidences, because it is a sum of increments of these primitives and continuous jump terms. It vanishes on the closed simplex. There are only countably many finite walks.

With endpoints supplied, collapse an entire diagonal-to-diagonal walk at one interior instant. Its summed edge weight vanishes at every position by full support. Thus any two paths from diagonal vertices to $v$ have equal sums by reversal. These sums define the asserted tree potentials. Next enter $v$ from a diagonal at time $s$ and retrace the edges at $t>s$. The difference identity gives
$$
 \int_s^t G_v(X)\circ dX=\Phi_v(X_t)-\Phi_v(X_s).
$$
Take rational times then continuity. The difference has quadratic variation $\int 2(G_v-\nabla\Phi_v)^T D(G_v-\nabla\Phi_v)\,dt=0$. Full support and ellipticity force the gradient identity everywhere.

Without endpoints the walk with no events gives $\int_0^T(G_v+\nabla H_v)\circ dX=0$ almost surely for every vertex. Here is the fixed-time detail. For driftless Brownian motion with any strictly positive initial density and smooth bounded periodic $J$, if $\int_0^T J\circ dX=0$ almost surely, its conditional expectation up to $s<T$ yields $\int_0^s J\circ dX=-u(T-s,X_s)$, where $u(t,x)=\int_0^t P_\tau(D:\nabla J)(x)\,d\tau$ and $P$ is the heat semigroup. Quadratic variation implies $J=-\nabla u(T-s,\cdot)$ for $0<s<T$. Sending $s$ to $T$ gives $J=0$. Hence $G_v=-\nabla H_v$. Use a single paired edge and the resulting continuous-piece identity to obtain $A_{vv'}=H_v-H_{v'}$ everywhere. This proves both tests.

## 4. Stationary rate and which internal fields are indispensable

Apply (3) to the total entropy coefficients. Suppose the silent graph in each observed block is connected, including the one-state case. Choose a root in each block and sum the silent log ratios from that root to $i$, obtaining $\phi_i(x)$. Check the following.

1. Every silent edge has $a_{ij}=\phi_j-\phi_i$.
2. $F_i-\nabla\phi_i$ depends only on the observed block and position.
3. $a_e-\phi_j+\phi_i$ depends only on the public event label and position for $e:i\to j$ visible.

These are exactly the endpoints-supplied test. In one direction (3) follows with $\Phi_{ij}=\phi_i-\phi_j$. Conversely, walk from the root pair silently to each coordinate to obtain this formula and then apply (3) to each kind of edge. The remaining continuous force and visible jumps are directly integrable along the movie.

**Theorem 2.** In this connected-block case the three tests are equivalent to $L_T/T\to0$. When they hold $L_T$ is bounded uniformly in $T$. When any fails, $L_T\ge\lfloor T/\tau\rfloor c_\tau$ with $c_\tau>0$ for **every** fixed $\tau>0$. The same lower bound holds without connectivity whenever the first test of Theorem 1 fails.

**Proof.** Success leaves $S$ equal to a visible additive functional plus the bounded change of $H_i+\phi_i$ on a compact space. Equation (1) bounds the loss by twice the bound on that change, independently of time. For failure, enrich the movie by the true hidden configurations at the ends of all successive intervals of length $\tau$ and at the terminal time. Conditional on this information the microscopic bridges factor over intervals for both forward and reversed Markov laws. This follows by factoring the path weights before normalizing within each interval. KL divergence of these conditional product laws adds. Stationarity gives the same expected conditional divergence $c_\tau$ on each full interval. By (1) and Theorem 1 it is strictly positive, since equal conditional laws would make $S$ measurable with the given endpoints. The final short interval contributes a nonnegative term. Discarding endpoint information can only increase loss. This also proves linear accumulation for arbitrarily strong fixed driving without a fast-switching limit.

For LDB of the form at the end of Section 2 and a common nonconservative force within each block, this reduces to a particularly simple prescription. The silent **fuel** costs must be constants $u_j-u_i$ independent of position and the visible fuel costs must agree within each label after subtracting these differences. Indeed $\phi_i+U_i$ differs within each block only by constants by test 2. If the mechanical forces differ, test their differences too. One must not apply the fuel-only prescription to the total entropy in that case.

**Disconnected silent classes.** Theorem 1 still applies as stated. For the rate, if its endpoint test passes put $Z=(i_0,i_T)$ and compute the posterior of $Z$ under reversal on the actual movie. The remaining loss is exactly
$$
 L_T=E_P[-\log P^R(Z\mid Y)]-H_P(Z\mid Y)
$$
where conditional Shannon entropy is between zero and $2\log|\mathcal I|$ for internal alphabet $\mathcal I$. This is (1) with the zero bridge term removed. Thus sublinear growth of the first term is the additional necessary and sufficient rate test, computable from the finite filter below as a long-time condition. It need not reduce to a finite list of algebraic tests. It cannot be dropped. On a circle let a fair hidden sign flip at constant rate, record every flip without direction, and let the drift be the sign times $v\ne0$, $D=1$. Reversal exchanges the two signs and leaves the movie law unchanged. The actual entropy rate is $v^2$. A known initial sign determines the entire hidden path, so the endpoint test passes. The posterior term carries the extensive loss.

## 5. Selecting fields and counting missing currents

For a finite menu of candidate conformation fields and marked reaction channels, try their subsets with the desired cost weights. Refine $c$ and public labels accordingly, including any observed block changes. Theorem 1 gives an exact feasibility test for each subset. Choose a least-cost passing subset. For steady entropy use Section 4. The tests specify *which* distinctions matter without assuming that a species name by itself fixes its thermodynamic role.

There is also a rank formula for freely synthesized real **additive** counters with constant linear decoding. For $p$ specified costs $B_l$ form the linear space of combinations $v\in\mathbb R^p$ passing the appropriate test of Theorem 1. The tree, gradient and edge defects are linear in $v$. If this space has dimension $b$, exactly $p-b$ extra real counters suffice. Keep a complementary basis of the costs and recover the passing combinations from the visible record. Conversely a linear decoder with $k$ new counters leaves at least $p-k$ independent combinations determined by the record, by its left kernel. This is a minimum under the stated linear convention. It does not bound arbitrary encodings, the number of hidden filter states, or the cost of restricting the basis to local sensors. For physical chemical fields one can test a finite set of spatial bins or smooth weights jointly, then require the test on a determining family for the field. If only total heat is sought, one weighted channel may suffice. If each fuel must be reconstructed, test all of them.

## 6. Generating the missing fluctuations

Here is an explicit construction for the spatial model. Under a driftless reference for $X$, propagate an unnormalized row of weights indexed by hidden conformation, initially proportional to the stationary density at $X_0$ on the given block. For the characteristic function of the missing reaction currents use a real vector $\theta$ and marks $a_e(X,t)$, including any chosen spatial tests. Between recorded events on a constant block use the Itô equation
$$
 d z_i=\left[-z_i\sum_{e:i\to j}k_e+
 \sum_{e:j\to i\ \mathrm{silent}} z_j k_e
                  \exp(i_{\rm c}\theta\cdot a_e)\right]dt
 +z_i b_i^T(2D)^{-1}\,dX ,
 \tag{4}
$$
where $i_{\rm c}^2=-1$. All coefficients are evaluated on the observed positions. At a recorded event replace the row by its product with the rectangular matrix whose entry $(i,j)$ sums $k_e\exp(i_{\rm c}\theta\cdot a_e)$ over consistent channels. Escape includes the visible hazards even when no visible event occurs. Sum the terminal row and divide by that sum at zero tilt. Endpoint weights may be inserted at the two ends. For the posterior of $Z$ keep a separate row for each starting state and retain its final components. For reversal one may evaluate the forward weights on the reversed movie and interchange the endpoints, using stationary initial densities.

To verify (4), expand each row over ordered hidden jumps. On a no-jump segment the weight is survival times the drift likelihood
$$
 \exp\left(\int b_i^T(2D)^{-1}dX-\tfrac12\int b_i^T(2D)^{-1} b_i\,dt\right)
$$
with Itô integral. At each jump the weight is the marked rate. Multiplying these factors, inserting silent jumps at all possible times and summing gives (4) by variation of constants. Absolute weights at imaginary tilt are bounded by their zero-tilt sum, finite almost surely by the finite reference density. A missing continuous force term uses the same segment expansion with the additional factor $\exp(i_{\rm c}\theta\cdot\int F_i\circ dX)$ on that segment, not an independent noise added to (4). Piecewise choices of the tilt give joint distributions of increments. Normalization produces the conditional law from Section 1, since common reference factors cancel. This construction can have memory and grow rapidly with particle count.

## 7. A powered moving particle with a reversible position movie

On the circle take $D=1$, two even conformations $+,-$, velocities $b_\pm=\pm v\cos x$, rates $k_\pm=a\pm(v/2)\sin x$ to the other conformation, with $0<v<2a$. Each stationary density is $1/(4\pi)$. Indeed the divergence of the positive-lane current is $-v\sin x/(4\pi)$ and its outgoing net reaction current is $v\sin x/(4\pi)$. Reversal negates the drifts and interchanges the two rates, exactly a relabelling of conformations. The position path law is reversible. Nevertheless the internal reactions switch the actual mechanical force. This is not an independent invisible rotor.

With $U_\pm=\mp v\sin x$ the chemical work on the forward reaction is
$$
 w(x)=\log(k_+/k_-)+2v\sin x .
$$
At fixed $x$ the chemical graph is a tree. Its only edge difference is a potential there. But $w$ varies with position, so moving between reaction locations breaks the silent test. Writing angular mean as $\langle\cdot\rangle$ gives
$$
 \dot S=\left\langle\frac{v\sin x}{2}w(x)\right\rangle
 =\frac{v^2}{2}+\frac{v^2}{2(a+\sqrt{a^2-v^2/4})}>0 .
$$
For the logarithmic part put $b=v/2$. Integration by parts gives
$\langle\sin x\log(a+b\sin x)\rangle=b\langle\cos^2 x/(a+b\sin x)\rangle=b/(a+\sqrt{a^2-b^2})$ by division and the elementary tangent-half-angle integral. Subtract the value at $-b$. Independently the continuous entropy contribution is $\langle v^2\cos^2 x\rangle$, and the jump part is the mean net current times the log ratio inside the integral. At $a=5/4$, $v=3/2$ the two contributions are $9/8$ and $1/2$, giving $13/8$ per particle per unit time. All of this positive rate is missing in the recorded movie.

Uniform chemostats can give the **same** motion. Choose $M>\max|w|$. Use two pathways with fuel costs $\pm M$ on the forward reactions, rate ratios $R_\pm=\exp(\pm M-2v\sin x)$. Split the backward rate $k_-$ into fractions $p,1-p$ with $p=(k_+/k_- -R_-)/(R_+-R_-)$. Both are strictly positive. Multiply each backward part by its ratio to obtain the forward parts. The aggregate rates are unchanged, while the physical entropy is strictly larger by the strict log-sum inequality on the two distinct ratios. Even the conformation movie alone now misses a pathway cost. The formula in the preceding paragraph is for the unsplit model.

Take independent copies at any particle number, or add free transverse Brownian motion to obtain a spatial suspension. The stationary one-body densities are constant and the total spatial current vanishes. The expected hidden cost is extensive. In the independent-copy limit the empirical weighted reaction measures divided by particle number converge on bounded space-time tests to their mean by the law of large numbers, with the positive steady rate above. Forgetting particle identities preserves reversibility of the visible process. The finite-particle tests allow interactions. No general hydrodynamic limit or finite-dimensional local Markov closure for arbitrary suspensions is assumed.

[Scope, literature and internal checks](review.md)
