# PC-14867 · Recovering histories, observables and predictive laws from local copies

## 1. What is selected

Here is a set-valued criterion. It takes a pure state, its Hamiltonian, the local tensor factors and a **regime** (accessible sizes, times, resolution, tolerated errors and descriptive complexity). It outputs histories together with the observables, cells, disjoint readers and low-complexity classical equations witnessing their selection. Any of these lists can be empty. The input need not include a preferred observable, a partition, distinguished fragments, or a particular classical trajectory or equation. It is important to specify what counts as macroscopic and predictive. A constant observable, a variable stored at one site, and an arbitrary table interpolating a finite data set cannot be excluded by redundancy alone.

We give an inverse construction with three parts.

1. With at least three exact readers, recover terminal labels by linear algebra. For each proposed **coding of those labels**, decide if any local projectors at the earlier times realize it. The answer uses supports of coherent children across *all* parents.
2. With errors, obtain an inverse linear screen for unknown macroscopic variables from readout vectors, without taking unstable exact supports. Give a complete joint feasibility criterion even for two readers.
3. Recover the classical law, report its prediction error under both history and fragment probabilities, and test the rule on spin models including a continuous-time limit.

The classification concerns a finite observation window at stated resolutions. All allowed designs within the regime are tested, even ones with strictly coarser information. No uniqueness of an observer-independent finest classical world is assumed. We describe finite systems first. The norm tests also make sense for specified finite regions in larger systems.

Fix $t_1<\cdots<t_K\le T$, $U(t,s)=\exp[-i(t-s)H]$ and final unmeasured state $\psi$. For a family of exhaustive projective decompositions $P_{j,a}$ define
$$
 Q_{j,a}=U(T,t_j)P_{j,a}U(t_j,T),\quad
 b_w=Q_{K,w_K}\cdots Q_{1,w_1}\psi,\quad p_w=\|b_w\|^2 .
$$
Then $\sum b_w=\psi$ and $\sum p_w=1$ by completeness applied respectively to vectors and squared norms. For a prefix $p$, $b_p$ is the coherent sum over its descendants, equivalently the corresponding partial product. The letter $p$ as prefix is distinguished by its subscript position.

For each of at least $r$ small disjoint terminal regions, require a single local POVM $(M_w)$ with the following error at most $\delta$ for **every** subset $D$ of words:
$$
 \|b_D\|^2+\langle\psi,M_D\psi\rangle
       -2\operatorname{Re}\langle b_D,M_D\psi\rangle\le\delta^2 ,
 \qquad b_D=\sum_{w\in D} b_w,\quad M_D=\sum_{w\in D}M_w . \tag{1}
$$
This is the operational definition of Qingyun Qian [#2985](https://github.com/OpenRSI-Foundation/physics-commons/issues/2985). In a local blank-ancilla extension write the PVM as $R_w$. The left side is $\|b_D-R_D\psi\|^2$ with blanks understood. Indeed the map $x\mapsto\sum_w\sqrt{M_w}x\otimes |w\rangle$ is an isometry that can be completed to a unitary from a fixed blank. Use separate ancillas for different fragments. Independent readability means local decoding without communication. Successful copies should be statistically correlated.

For reference, set $c_w=R_w\psi$, $q_w=\|c_w\|^2$. At **every** depth, including the leaves, the coherent prefix errors $e_p=b_p-c_p$ satisfy
$$
 \sum_{|p|=j}\|e_p\|^2\le4\delta^2 . \tag{2}
$$
The sum of the errors is zero. Multiply them by independent random signs. Each signed sum is twice a subset error, and its mean squared norm is the left side. Cauchy–Schwarz on the differences of squared norms gives $\mathrm{TV}(p,q)\le2\delta$. Also $|\|b_D\|^2-\sum_{D}p_w|\le4\delta+\delta^2$ by comparison with $\|c_D\|^2$. For two readers the sum of squared differences of their word vectors equals twice the probability of disagreement by commutativity, so their disagreement probability is at most $8\delta^2$. These uniform bounds at the leaves are from #2985. We use (2) **backwards** to constrain the generators.

## 2. Exact inverse, including the unread remainder

Enumerate disjoint allowed terminal fragment tuples. Suppose first that the tuple has at least three members. Restrict local matrices to supports of the reduced states of $\psi$ on the fragments. Find tuples $(A_i)$ by the linear equations
$$
 A_i\psi=A_j\psi,\qquad A_i^\dagger\psi=A_j^\dagger\psi
                    \quad\text{for every }i,j . \tag{3}
$$
All matrices act as the identity on spectator factors in the tensor embedding. The rest of the universe need never hold a copy. The tuples form a commutative finite-dimensional unital star algebra. Indeed if $i,j,k$ are distinct then
$$
 A_i B_i\psi=A_i B_k\psi=B_k A_j\psi=A_j B_j\psi.
$$
Transferring just between $i$ and $j$ also gives $A_i B_i\psi=B_j A_j\psi$. On the support the action of a local operator on $\psi$ is faithful, since its squared vector norm is $\operatorname{Tr}(\rho_i A_i^\dagger A_i)$. This proves commutation and, applying the same reasoning to adjoints, closure. Joint diagonalization of a Hermitian basis gives the minimal projections $E_{\ell,i}$, with joint eigenspaces of identical character kept together. Write $v_\ell=E_{\ell,i}\psi$. These vectors are independent of $i$, nonzero, orthogonal and sum to $\psi$.

Every exact word decoder on the tuple gives a partition of these atoms. To see this for effects, with zero error the dilated $R_w\psi=b_w$ is already in the blank space. Thus $M_{w,i}\psi=b_w$ and $\operatorname{Tr}\rho_i(M_{w,i}-M_{w,i}^2)=0$. The action preserves the marginal support because another site can implement it. Positivity of $M-M^2$ and support faithfulness then give projections there. An exhaustive family of projections summing to identity is pairwise orthogonal. The projections satisfy (3), so are sums of atoms. Conversely any partition can be read at all the sites, extending the projections off support at will. This step is a convenient algebraic form of the common-label idea in Riedel's work on local orthogonality and redundant records. We need a further test for temporal realizability.

**Inverse prefix theorem.** Assign each atom a word, allow unused words of probability zero, and put $c_p=\sum_{\ell:\,w(\ell)\text{ begins with }p}v_\ell$. For an allowed support $S_j$ at the $j$th time form
$$
 u_{pa}=U(t_j,T)c_{pa},\quad
 L_{j,a}=\operatorname{span}_{|p|=j-1}
 \operatorname{supp}\operatorname{Tr}_{S_j^c}|u_{pa}\rangle\langle u_{pa}| .
 \tag{4}
$$
There exists a sequence of local PVMs on those supports realizing the proposed word vectors **if and only if** $L_{j,a}\perp L_{j,b}$ for every $a\ne b$ at every time. All such PVMs are exactly the orthogonal completions of these supports.

Necessity follows from summing future alternatives of each actual history, which places every $u_{pa}$ in the range of $P_{j,a}$. For sufficiency decompose the unused complement arbitrarily among the outcomes. Applying $P_{j,a}$ to $U(t_j,T)c_p=\sum_b u_{pb}$ now retains exactly $u_{pa}$. Induction from $c_\emptyset=\psi$ proves the conclusion. For arbitrary global projectors this check is automatic for orthogonal word vectors. The local or structural restriction matters. Requiring a repeated PVM on a fixed support just pools the spans across the corresponding times. A specified algebra of macroscopic observables adds conditions to the completions as below.

Thus in the exact case the search over terminal assignments is finite, followed by explicit support tests, even when the possible projectors form a continuum. For two readers (3) need not commute, as the two halves of a maximally entangled pair show. Section 4 works for two or more. Distinct tuples may select incompatible descriptions. Nothing here invokes a non-overlap theorem between *different* tuples.

## 3. Finding variables without exact supports

Take a dictionary $D_l$ of Hermitian operators built from the local factors, such as all one-site basis elements averaged over blocks, or sums of bounded range terms. Write $X=\sum_l x_l D_l$ with real unknown coefficients, $\|X\|\le1$. Let $|z_{j,a}|\le1$ be its as yet unknown cell values. At each time require the cells to reduce $X$ and $\|(X-z_{j,a})P_{j,a}\|\le h$. Use any one readout, on its dilation if necessary. Form a real linear map in $(x,z)$ with rows (vector blocks)
$$
 {\cal L}_j(x,z)_{pa}=(X-z_{j,a})U(t_j,T)c_{pa}. \tag{5}
$$
Ancillas are spectators for $U$ and $X$. Every valid solution satisfies
$$
 \|{\cal L}_j(x,z)\|_{\rm stack}\le h+4\delta . \tag{6}
$$
Indeed replacing $c$ by actual prefix vectors gives bound $h$ by their total squared norm one, and the replacement costs at most twice the square root of (2). Stack across times and project away the columns for unknown centers by orthogonal least squares. The coefficient vector in right singular directions of singular value $\ge s>0$ has norm at most $\sqrt K(h+4\delta)/s$. This is a rigorous exclusion screen conditional on a readout. It also applies to repeated variables, or to a pooled dictionary with time-dependent coefficients. A low singular value is only a candidate. It does not certify locality of the cells or correct decoding.

For exact point spectra, zero residual says every back-propagated child lies in the specified eigenspace. If centers distinguish letters, the corresponding spectral projections on the occupied subspace suffice. Unoccupied joint eigenvalues still need an admissible cell. At finite resolution use the full test below. One may also screen physical reader effects before dilation by replacing $c_{pa}$ in (5) by $M_{pa}\psi$, since projection onto the blank can only reduce the error. No exact support is taken on a perturbed state.

### A quantitative local obstruction and a converse

Fix one decoder and word assignment, the support at each time and a local PVM completion candidate. Use the actual decoder vectors $c_{pa}$ in (4), including dilations. Form the small matrices
$$
 D_{j,a}=\sum_p\operatorname{Tr}_{S_j^c}|u_{pa}\rangle\langle u_{pa}|,\qquad
 E_j=1-\sum_a\operatorname{Tr}(P_{j,a}D_{j,a}).
$$
Their total trace at each depth is one. For a binary alternative the minimum of $E_j$ over unrestricted local PVMs is $(1-\|D_{j,0}-D_{j,1}\|_1)/2$, attained by projecting on the positive part of the difference and its complement. This is binary state discrimination, since maximizing the trace against a projector sums the positive eigenvalues. It directly supplies a candidate *earlier* variable from a *later* reader. Further restrictions on the PVM can only increase the minimum.

A necessary condition for (1) is $E_j\le4\delta^2$ for every $j$. In fact $E_j=\sum_{p,a}\|(1-P_{j,a})u_{pa}\|^2$, and the corresponding actual children have no such leakage. Apply (2). Conversely let there be $m_j$ letters at step $j$ and $M$ total words. For the PVMs used to compute $E_j$, any union error against this decoder is at most
$$
 \frac{\sqrt M}{2}\sum_{j=1}^K\sqrt{m_j E_j}. \tag{8}
$$
Indeed the single-step defect $P_{j,a}\sum_b u_{pb}-u_{pa}$ splits orthogonally into the missed part of $u_{pa}$ and the sum of wrong-child arrivals. Cauchy–Schwarz on the latter and summation over $a,p$ bound the squared stacked defect by $E_j+(m_j-1)E_j$. The map from a stack of parents to all their projected children preserves the stacked norm. The triangle inequality therefore accumulates the square roots. At the leaves the sum of the error vectors vanishes. A subset error is half a signed sum, proving (8). Apply this bound separately for each reader with the *same* history PVMs. These tests can certify or eliminate a proposed coding directly. The size-dependent sufficient estimate can be loose, so retain (1) for decisions in the gap.

## 4. Joint selection and predictive equations

Here is one explicit operational regime and an exhaustive algorithm. Its structural choices can be varied **before** testing. They are size and model classes, not fitted histories.

* Enumerate supports, time grids from a finite schedule, word sizes, and disjoint small fragment tuples under size budgets. Use all blocks with at least $N$ sites for the macroscopic variables and all permitted unit-norm intensive sums $X^a=N_B^{-1}\sum_{i\in B} X_i^a$ of local terms on block $B$ of size $N_B$. Each term is Hermitian with norm at most one. Allow several coordinates, with bounds on overlap, dimension and range specified by the regime. Such a mean changes in operator norm by at most $2m/N_B$ when $m$ terms are replaced. This makes locality alone insufficient to call a microscopic bit macroscopic. More generally choose any bounded local dictionary and a stated sensitivity budget.
* Solve for the coefficients, cells and centers. One concrete class uses commuting coordinates and joint spectral bins on the supports, with each coordinate within $h$ of its center. Introduce unknown local orthogonal projections summing to identity. Impose commutation with all the coordinates and $(X^a-z^a_{j,b})^2P_{j,b}\preceq h^2P_{j,b}$. To make them genuine coarse grainings of the coordinates alone, require eigenvectors with equal coordinate tuple to have the same label. This can be implemented with simultaneous eigenbases and a disjunction over assignments of basis vectors to cells, forcing equal tuples into the same cell. Alternatively use rectangular bins with unknown cuts and a fixed convention for ties. Each time may have its own support, and no commutation at different times is required. For noncommuting coordinates a different admissible design uses $\|(X^a-z^a_{j,b})P_{j,b}\|\le h$ without the reducing condition and reports this as within-cell RMS localization. Formula (6) still applies.
* Require nontriviality, for instance two initial outcomes of weights at least $\pi>0$ with center separation $d>2\sqrt{d_X}h$, where $d_X$ is the number of coordinates. For moving histories one can require a minimum RMS displacement. Specify a classical model budget in the chosen coordinates. An example is a single autonomous polynomial difference equation $z_{j+1}=F_\theta(z_j)$ of bounded degree and coefficient size on a regular grid, fitted across all histories. Another is a proper orthogonal step representing samples of a constant skew-generator flow. Use far more occupied transitions than free parameters and, when desired, require predictions on a later part of the grid with parameters identified from the early part. Never allocate a parameter per path.
* Impose (1) for each designated reader **jointly** with the above unknowns, using the actual products of projections. For each word define $z_j(w)$ from its cells. Allow the word if some initial value $y$ in a prescribed compact domain gives
$$
 \max_{1\le j\le K}\|z_j(w)-F_\theta^{\,j-1}(y)\|\le w_0 . \tag{7}
$$
  Keep a design if the total $p$-weight of allowed words is at least $1-\eta$. One may anchor $y$ at the first center. The same coefficients must serve all the words. The tube is a maximum over the whole grid, not an average over times.

**Completeness at the declared resolution.** For finite dimensions and algebraic propagator, state and budget entries, this rule outputs an exact semialgebraic description of all selected variables and cells, or proves emptiness. In detail, enumerate a subset of words with total weight at least $1-\eta$, introduce one initial value per selected word, and impose (7) with new variables for the successive iterates. Use real and imaginary parts for the operator constraints, products for the branch recursion, and principal minors for positivity. Entries in (1) are then real polynomials. Equalities, inequalities, implications and finite unions suffice for all the other conditions. Projection by real closed field quantifier elimination gives the output including witnesses if retained. Conversely any actual family satisfying the definition gives a feasible point by inserting its operators, readers and successful paths. Every feasible point realizes precisely those histories by the projection identities, and the readout and tube bounds follow directly. There is no efficiency claim for this last exhaustive step. The exact inverse and linear screen precede it or can restrict it. With general real inputs these remain mathematical criteria. Certified enclosures decide cases with adequate margins or give inner and outer feasible sets by universal and existential enclosure parameters. A finite decision at an exact transcendental equality is not claimed.

**Interpretation.** The measured record of the whole path follows (7) except with probability at most $\eta+2\delta$. Simultaneous agreement of $r$ copies and the tube costs at most $\eta+2\delta+8(r-1)\delta^2$ by comparing to the first. Coherent weight outside is at most $\eta+4\delta+\delta^2$. A point anywhere in each joint cell adds at most $\sqrt{d_X}h$ to the tube radius. Thus a sequence of regimes with these errors tending to zero selects quasiclassical histories on the observed grids. A sampling rule alone says nothing between samples.

**Identifying a law.** For an affine or polynomial dictionary $\phi$ with free output matrix $C$, construct $G=\sum p_w\phi(z_j)\phi(z_j)^t$ and $B=\sum p_w z_{j+1}\phi(z_j)^t$ by summing over training steps and words. The least-squares fit is $BG^{-1}$ when $G$ is invertible. This follows by expanding the square. A lower eigenvalue floor on $G$ and validation of (7) on the entire grid are semialgebraic restrictions. They exclude unidentifiable fits. For singular $G$ report the ambiguity on its null space or decline that fit. For proper rotations one can require the recovered matrix to be orthogonal with determinant one, or minimize on that group. Such a matrix has a real skew logarithm by its planar rotation blocks and paired minus eigenvalues. Fixing an angular speed range avoids sampling aliases when it gives a unique admissible logarithm. For general Lipschitz continuous-time equations one may supply a bounded-complexity vector-field class and validated flow enclosures in (7). The exact elimination statement applies to semialgebraic step families.

Two solutions assigning the same events to the same branch vectors up to relabeling or merging and giving the same coarse path after coordinate conversion may be retained. The procedure does not force a choice between them.

## 5. Three tests

### A. Recovering a law, with a competing decoherent family

Two blocks of $N\ge2$ spins start in an equal superposition of four strings. On string $(x,y)\in\{\pm1\}^2$, every spin of block one has $Z=x$ and every spin of block two has $Z=y$. Attach three four-level fragments initially blank. For the first seven unit steps take the data permutation which swaps the blocks and flips the first output block. The state of every string at the next step has labels $(-y,x)$. After the eighth observation copy the current pair reversibly to all three fragments by controlled addition modulo four. The rest of the data is kept. This can be a single time-independent Hamiltonian. With a finite clock take the unitary $W=\sum_j |j+1\bmod L_c\rangle\langle j|\otimes V_j$ for these scheduled gates (identity elsewhere, clock period longer than the experiment). Any Hermitian spectral logarithm with $e^{-iH}=W$ works. Start in clock position zero. This realization concerns samples at integer times. It needs no intermediate intervention.

Each fragment has full support. Equation (3) gives the common diagonal algebra on four labels. Changing one copy to an off-diagonal label creates a string orthogonal to every corresponding change of a different copy. Matching the remaining diagonal entries gives four atoms. Pull them back by the known propagators. Seek intensive one-site sums with an unknown traceless Hermitian term repeated within each block. On every pulled-back individual string an $X$ or $Y$ Pauli component generates a one-spin flip with amplitude proportional to $a\pm i b$, orthogonal to that string, with distinct flipped strings for different sites. Requiring zero *on-string* residual in (5) forces both real coefficients to vanish. One obtains precisely the span of the two block $Z$ means. The condition can be tested on an assignment with the four atoms distinct already at time one. There is no need to search arbitrary rotations of the many-body Hilbert space. The zero occupied residual allows coarse bins of positive width on the rest of the spectrum.

Choose the basis localized to the individual blocks, normalize its sign convention, and bin each mean by nearest centers $-1,-1/2,0,1/2,1$ with fixed tie breaking. The bin radius is $1/4$. Only the four corners have weight. A product of the two mean projectors selects the assigned strings at each step, so (4) is satisfied. There are four equiprobable histories and each terminal fragment decodes the entire word. For a linear two-coordinate step, the unweighted initial Gram matrix is $4I$. The fit from just the four first transitions is
$$
 R=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
$$
It predicts all six subsequent transitions from each string, giving sampled rotation, with zero tube error and no lookup table. Alternate coordinate signs conjugate this law.

By contrast, take one final decomposition into the four normalized Walsh superpositions of the data strings (and the orthogonal complement) on the data alone, with trivial earlier projections. It is exactly decoherent. Conditioning on any Walsh outcome leaves a superposition of the four triple-copy strings with equal moduli, so every individual fragment has the same maximally mixed state for every outcome. Even optimal local guessing succeeds with probability only $1/4$. This fails exact record selection already before any macroscopic filter.

### B. A sharp failure of checking only one-time sums

Start with two data qubits in $|++\rangle$, where the signs denote the $X$ basis. Between the first two samples use
$$
 V=|+\rangle\langle+|\otimes I+|-\rangle\langle-|\otimes X .
$$
Afterwards undo $V$ and copy the two computational bits to three separate blank fragments. The clock construction above realizes the schedule. Tentatively label the four copied atoms by words $xy$ with first sample on the first qubit and second sample on the second. Back at the first time each individual atom is $|xy\rangle/2$. Both marginal tests pass. Summing over $y$ at the first time yields the appropriate computational component, and $V|+y\rangle=|+y\rangle$ gives the corresponding sum over $x$ at the second.

But each individual child at time two equals $V|xy\rangle/2$, maximally entangled up to its norm, with full local support on the second qubit. The two child spans in (4) coincide. No local second PVM realizes this labeling. For the computational PVM the sum of squared defects of the four children is exactly one. Here $D_{2,0}=D_{2,1}=I/4$, so even the best local second PVM with this assignment has $E_2=1/2$. Thus $\delta\ge 1/\sqrt8$ for the specified word readout. Even perfect individual records of both isolated alternatives can misidentify their history.

### C. Noisy empirical coordinates with continuous dynamics

There is also a model without a clock. On two $N$-spin blocks take $H=\frac{\omega}{2}\sum_i Y_i$, acting trivially on the fragments. In each of four equal coherent components choose $(x,y)$ from $(1,0),(0,1),(-1,0),(0,-1)$. Put every spin of the first block in the pure state with Bloch vector $(y,0,x)$ and every spin of the second in $(-x,0,y)$. Tensor each component with three copies of its initial direction on separate four-level fragments. Those tags are orthogonal even though the spin products need not be. Each component stays a product. Its two $Z$ means at all times are exactly
$$
 (x\cos\omega t-y\sin\omega t,\ y\cos\omega t+x\sin\omega t).
$$
Their variances are at most $1/N$ each. At spacings $\pi/(2\omega)$, one block is sharp and the other comprises independent unbiased spins in a $Z$ measurement. The same grid as in A has probability at most $\alpha=2e^{-N/32}$ of missing the correct cell on an undisturbed component at a given sample. This follows by applying the exponential Markov bound with $\cosh s\le e^{s^2/2}$ to the two tails at $N/4$. It is a bound for the unmeasured evolution.

Here is the disturbance and coherent-union check. Work on one normalized tagged component $v$ in the terminal picture. Let $v_0=v$ and $v_j=Q_{j,a_j}v_{j-1}$ for the intended word. With $d_j=v_{j-1}-v_j$,
$$
 S=\sum_j\|d_j\|^2=1-\|v_K\|^2,\qquad
 S+\|v-v_K\|^2=2\operatorname{Re}\sum_j\langle (I-Q_{j,a_j})v,d_j\rangle
 \le 2\sqrt{K\alpha S}.
$$
Hence $S\le4K\alpha$ and $\|v-v_K\|\le\sqrt{K\alpha}$ by completing the square. The total squared norm of the other word vectors is $S$. For any event their summed vector norm is at most $\sqrt{25^K S}$ by Cauchy–Schwarz. Thus the label readers on the three fragments attain
$$
 \eta\le4K\alpha,\qquad
 \delta\le\sqrt{K\alpha}+\sqrt{4K\,25^K\alpha}.
$$
The bounds combine across components by orthogonality of the tags, with no factor from the number of tags. In (7) use the exact quarter turn and zero width for centers. The correct labels are separated, so their probabilities stay nontrivial as $N$ grows. Fixed-horizon empirical errors vanish. For $K=8,N=4096$ even this loose bound gives $\delta<10^{-19}$ and $\eta<10^{-50}$. The proof uses a known size bound, without simulating thousands of spins. The exponential factor in $K$ is explicit. If desired, let the half-width $h$ decrease using a uniform grid including the five original centers, with $Nh^2$ growing faster than $K\log(1/h)+\log K$. Replace $\alpha$ by $2e^{-Nh^2/2}$ and 25 by the new number of joint cells. The same proof applies.

There is continuous-time information in this example beyond the sampled predictions. In each tagged branch the means solve $\dot z=\omega Rz$ and the sum of the two mean-square deviations from that curve is at most $2/N$ uniformly in time. On the normalized successful history the state propagated to any specified time differs in norm from the undisturbed tagged component by at most twice $\sqrt{K\alpha}$ when comparing within its tag, by the norm bound above and unitarity. This is a statement about the normalized projected vector in a tag sector. It does not impose joint simultaneous values for all unmeasured times.

## 6. Scope

This is a constructive selection criterion, including synthesis and impossibility tests at the chosen resolution. It answers which families can be selected, without asserting that all Hamiltonians contain such a family. The cutoffs on macroscopic size and acceptable prediction are physical inputs. One can report the full tradeoff over those cutoffs. For infinite-dimensional systems on a tensor product with well-defined propagators the vector tests, local-support necessity and sufficiency (closed spans), and probability estimates are unchanged. Equations (3) and (4) still give finite atom enumeration for finite-dimensional readers with an arbitrary unread remainder. The finite algebraic algorithm carries no general decision claim for infinite-dimensional readers, arbitrarily long times, or arbitrary differential equations.

See [review.md](review.md) for comparisons with earlier work and [check.py](check.py) for finite diagnostics.
