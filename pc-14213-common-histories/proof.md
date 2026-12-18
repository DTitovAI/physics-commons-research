# When redundant records support a common history

Denis Titov · Independent researcher · [Physics Commons PC-14213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14213)

## 1. Compatibility has two different operational meanings

We treat finite grids, finite-outcome projective decompositions of the identity (PVMs), fixed evolution and a fixed initial density operator. Families may interleave arbitrarily. Use the ordinary history refinement retaining the given alternatives at their specified times, with identities at unused times. This is the framework notion in [Griffiths, Sec. IV](https://arxiv.org/abs/quant-ph/9606004). We also give the result for a weaker requirement of representing the same branch vectors by joint terminal records.

Transport all events by the fixed dynamics to the final time. Let $\psi$ be the freely evolved unit vector, purifying a mixed state in an inert reference if necessary. Write $u_h=C_h\psi$ for the product of the transported projections in chronological order, latest factor on the left. Then $\sum_h u_h=\psi$ and $\sum_h\|u_h\|^2=1$, by completeness and the isometry $v\mapsto(P_xv)_x$. Use medium decoherence, namely orthogonality for distinct labels. Also track the probability error under **arbitrary** coarse graining:
$$
 \Delta(u)=\max_E\left|\left\|\sum_{h\in E}u_h\right\|^2-
                                  \sum_{h\in E}\|u_h\|^2\right|.       \tag{1}
$$
A zero value in (1) tests only real interference. A separate Gram bound below controls complex interference as well.

**Exact criterion.** Competing families have a common decoherent refinement precisely if the PVMs at each common time commute across families and the chronological family made from their same-time intersections is decoherent. Indeed every common refinement contains the cylinder events of the original histories, hence their intersections. This also follows in the temporal tensor product, where the cylinder event acts on its own time factor. In particular, two histories at different times are never required to commute as operators on the single-time Hilbert space. Coarse graining preserves orthogonality by summing branch vectors. Conversely the intersection family itself works. This standard criterion clarifies the additional dynamical check. If same-time events commute we will list them successively at that time in any fixed order. We make no assertion that small record errors repair noncommuting prescribed projectors.

For one family a terminal fragment readout $R=(R_h)$ has error
$$
 e_R=\sum_h\|(I-R_h)u_h\|^2 .                                    \tag{2}
$$
This is the mean error on the ensemble of branch states with their Born weights. A worst-case conditional error bound implies the same bound on (2). Local POVMs can use separate initially pure ancillas and local projective dilations. A record of the full history also gives a terminal prefix readout by summing its projections. No independence or global nondisturbance of the readouts is presumed.

At zero error, $R_h\psi=u_h$ by summation. Thus for **terminal branch-vector representation**, one mutually commuting full readout per family suffices. Their product PVM acting on $\psi$ gives common orthogonal vectors with exactly the prescribed sums. For finite lists a direct test for this branch-vector problem requires nonnegative joint weights on label tuples whose two-label marginals are the cross inner products of the requested branch vectors (including the same-family tests). For a representation in the same Hilbert space require also that the number of positive joint weights fit its dimension. Necessity follows by summing orthogonal vectors. For sufficiency, build orthogonal coordinate vectors of the prescribed lengths and sum them to the individual labels. Their Gram matrix agrees with that of the given vectors. The resulting isometry of spans extends into the given space under the dimension condition. Use the full Gram data for this test, including zero overlap within a family between distinct labels. This last test concerns vectors only and imposes no locality on their representation.

## 2. Perfect small copies can hide the largest possible disturbance

Take two system registers in $|s\rangle\otimes(\sqrt p|0\rangle+\sqrt{1-p}|1\rangle)$, with $|s\rangle=m^{-1/2}\sum_{i=1}^m|i\rangle$, $m\ge2$, $0<p<1$. At time one the first family uses computational $P_i$ on register one. At time two the second uses $Q=|s,0\rangle\langle s,0|$ and $I-Q$. Evolution between these times is identity. **After both**, copy the first register in its computational basis and the flag in its computational basis to two disjoint banks of arbitrarily many fresh registers by a unitary. Each register in its bank perfectly decodes its own history. In particular on the unprojected input the two alternatives of the second family yield exactly the flag-zero and flag-one branches. The two families separately decohere. Nevertheless
$$
 \|Q\psi_{\rm in}\|^2=p,\qquad
 \sum_i\|QP_i\psi_{\rm in}\|^2=p/m.
$$
The common chronological family fails (1) by at least $p(1-1/m)$. Even $m=2,p=1/2$ gives $1/4$. All histories can include an additional independent nontrivial earlier event on a spectator with its own copies. Group over that outcome to retain the gap. Thus using genuine multitime histories does not remove the obstruction.

For this insertion test $1-1/m$ is the sharp supremum. The squared norm of a sum of $m$ vectors is at most $m$ times the sum of their squared norms. Apply this to $QP_i\psi_{\rm in}$ and to $(I-Q)P_i\psi_{\rm in}$ for the other direction. Take $p\uparrow1$. The numerical obstruction is independent of the number of copies. The final-time conjugate of $Q$ can touch all first-register copies. For instance its action on a copied basis string with flag zero creates a superposition with every first-register label.

## 3. A sufficient locality condition and a quantitative estimate

Index the families by $i=1,\ldots,k$. Write $h_i$ for the number of complete labels of family $i$, counting zero branches. For a prefix $a$ in that family write $u^i_a$ for its original branch vector, so its completions sum to it. Choose one reference PVM $R^i$ per family, commuting between families. For the prefix length $l$ write $R^i_a$ for the coarse readout and set
$$
 \delta_i(l;R)=\left(\sum_{|a|=l}\|u^i_a-R^i_a\psi\|^2\right)^{1/2}
 \le \sqrt{h_i e_{R^i}} .                                      \tag{3}
$$
At length zero the defect is zero. To see the bound, first take a list of $b$ alternatives with readout error $e$. The sum of the squared off-label parts is $e$. The error in the correct subspaces is the squared norm sum of $R_a\sum_{a'\ne a}u_{a'}$, at most $(b-1)e$ by Cauchy–Schwarz and completeness. A prefix with $b$ labels has $h_i/b$ possible completions per label, padding out the Cartesian history grid. Its readout error is at most $(h_i/b)e_{R^i}$ by Cauchy–Schwarz on the completions. This proves (3) without assuming orthogonality. At complete length (3) quantifies the terminal representation in §1.

For the merged chronological list, consider a step of family $i$ with event PVM $(P_x)_x$. Just before it, the current length in family $j$ is $l_j$. Denote the current prefix in family $i$ by $a$ and those of all other families together by $b$. Let $T_b$ be the product of their reference prefix projections. **At this step only** one can replace the other readouts by copies, forming $\widetilde T_b$. Require the chosen projections from different families to commute, including during one-at-a-time replacements and with family $i$'s reference projections. Disjoint banks suffice. Copies of the same readout need not commute with one another. Let
$$
 \begin{aligned}
 \rho_j&=\left(\sum_{|c|=l_j}\|(R^j_c-\widetilde R^j_c)\psi\|^2\right)^{1/2}
       \le \delta_j(l_j;R)+\delta_j(l_j;\widetilde R),\\
 \kappa&=\left(\sum_{a,b,x}\|[P_x,\widetilde T_b]R^i_a\psi\|^2\right)^{1/2},\\
 d_{\rm step}&=\delta_i(l_i;R)+\delta_i(l_i+1;R)
                  +2\sum_{j\ne i}\rho_j+\kappa .
 \end{aligned}                                                   \tag{4}
$$
Use $\rho_j=0$ for unchanged readouts. Empty prefixes have identity projection. Let $D$ be the sum of the step bounds, using the best available choice separately at every step. For $N=\prod_i h_i$ let $v_h$ be the merged chronological branches and $w_h=(\prod_i R^i_{h_i'})\psi$ the common terminal vectors, with $h_i'$ the component label of tuple $h$.

**Theorem.** With same-time compatibility as above,
$$
 \left(\sum_h\|v_h-w_h\|^2\right)^{1/2}\le D,\qquad
 \|\operatorname{Gram}(v)-\operatorname{Gram}(w)\|_1\le 2D.        \tag{5}
$$
The second norm is the trace norm. The Gram matrix of $w$ is diagonal. In particular the diagonal distributions have total variation distance at most $D$, and for $N\ge2$
$$
 \Delta(v)\le 2\sqrt{N-1}\,D+(N-2)D^2 .                          \tag{6}
$$

**Proof.** At the current prefixes the reference array is $T_b R^i_a\psi$. Compare application of $P_x$ to that array with the next reference array $T_bR^i_{ax}\psi$. On each side replacing the other copies costs at most $\sum_{j\ne i}\rho_j$ as seen by telescoping one family at a time and summing squares through the commuting PVMs of the remaining families. On the first side application of $P_x$ and stacking over $x$ is isometric. Moving $P_x$ through $\widetilde T_b$ costs $\kappa$. Summing squares over $b$ removes that PVM. The remaining difference between $P_x R^i_a\psi$ and $R^i_{ax}\psi$ costs at most the two own-family defects by inserting $P_xu^i_a=u^i_{ax}$. The initial arrays agree. Each chronological step is isometric on the array, so the errors add as in (5). Regard the final arrays as matrices of columns. Their Hilbert–Schmidt norms equal one. Expand the difference of their two Gram matrices and use the trace-norm product bound.

For (6) let $W_j$ be the terminal joint projections. Their error on $v$ is $e\le D^2$. Split the coarse sum by $W_j$. In sector $j$ only column $j$ can be correct. Cross terms of correct with wrong columns contribute in absolute value at most $2\sqrt{(N-1)e(1-e)}$ after summing over sectors. Cross terms between wrong columns cost at most $(N-2)e$ by $2ab\le a^2+b^2$. This proves (6).

### Spatial meaning

If at every step the transported event has a support missing one full copy of each other **already started** family, take those copies in (4). With disjoint banks this gives $\kappa=0$. In particular if the union of supports of the alternatives at that step meets at most $s_j$ of $r_j$ disjoint fragments of each such family, then $r_j>s_j$ suffices. It need not be the same spare copy at different steps. Perfect records give $D=0$. The equality case $s_j=r_j$ admits §2 even when both banks have unboundedly many copies. This is a worst-case guarantee and does not say every contact destroys compatibility.

One can propagate each event support **forward** through the known unitary to check this condition. Alternatively propagate each candidate fragment backward to the event time. If all commutators in (4) have operator norm at most $\eta$, then $\kappa\le\eta\sqrt{\#x\,\#b}$ by normalization over $a$. If each transported $P_x$ is within $\xi$ in operator norm of an operator missing the chosen copies, use $\eta=2\xi$. These estimates require no spatial metric. When a PVM of several disjoint records has conditionally independent errors at most $e_0<1/2$ on each full branch, a majority decoder on $r$ such records, all outside the relevant support, has error at most $(2\sqrt{e_0(1-e_0)})^r$. Apply the exponential moment bound to at least $r/2$ errors with multiplier $(1-e_0)/e_0$ per error, treating zero separately. One can combine copies this way whenever disjointness between families is preserved. Correlated copies alone give no such amplification.

## 4. Sharp effects of imperfect records even with protected geometry

Consider an earlier PVM $P_1,\ldots,P_m$ and a later PVM $(Q_b)$. Suppose one readout $(R_i)$ of the earlier outcome commutes with every $Q_b$ in the common final frame. Write $e$ for (2) on the earlier family. Here the number of later outcomes drops out:
$$
 \Delta\le 2\sqrt{(m-1)e(1-e)}+(m-2)e,\qquad m\ge 2.              \tag{7}
$$
Indeed, split the coarse sum into mutually orthogonal sectors $(R_j Q_b)_{jb}$. Each sector has at most one correct and $m-1$ wrong earlier indices. Summed over $b,j$ the squared wrong norms are at most $e$ by commutation and completeness. The cross-term argument in (6) gives (7).

**Binary optimum.** For $m=2$ the sharp bound at specified error $e$ is
$$
                   \Delta\le\sqrt{e(1-e)}.                     \tag{8}
$$
A coarse event chooses sets $B_0,B_1$ of later outcomes. Write $E=\sum_{b\in B_0\cap B_1}Q_b$. The discrepancy is the absolute real part of $\langle P_0\psi,(2E-I)P_1\psi\rangle$ by orthogonality of $P_0\psi,P_1\psi$. The reflection commutes with the two record projections. In each record sector one column is correct, the other wrong, so Cauchy–Schwarz gives (8).

Attain (8) using a system of two qubits in $|+\rangle(c|0\rangle+s|1\rangle)$, $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$, $c=\sqrt{1-e},s=\sqrt e$. At the first time use the even and odd computational parity projections. At the later time use the $X$ basis on the second bit. Finally make as many copies as desired of the first bit in $Z$ and the second in $X$ in distinct banks. The earlier branch vectors before copying are
$$
 (c|00\rangle+s|11\rangle)/\sqrt2,\qquad
 (s|01\rangle+c|10\rangle)/\sqrt2.
$$
Every first-bank fragment reads parity with error $e$ on each branch, every second-bank fragment has zero error, and the later PVM leaves the first bank alone. Without inserting parity, the plus probability is $1/2+cs$. With the insertion, the sum is $1/2$. This realizes equality, already with binary records. For an error guarantee $e\le\epsilon$, take $e=\min(\epsilon,1/2)$ for the worst case. Errors on all copies in a bank are identical.

**Many alternatives.** The order $\sqrt{me}$ in (7) for small $me$ is essential. Split $m=2h$ labels into equal groups $L,R$ with unit uniform vectors $l,r$. Take initial vector $(l+r)/\sqrt2$. Rotate $l\mapsto c l+s r$, $r\mapsto-s l+c r$ by a real angle $\theta$ ($c=\cos\theta,s=\sin\theta$), acting as the identity on the orthogonal complement. The first PVM uses the rotated basis vectors. The later one reads which unrotated group. Copy the unrotated label and the group to disjoint banks after both times. The group event commutes with the earlier readout. Each rotated column has the same diagonal amplitude $1-(1-c)/h$ and sends squared mass $s^2/h$ to the opposite group. The Born weights of the two sets of rotated columns are $(c+s)^2/2$ and $(c-s)^2/2$. Therefore
$$
 e=1-\left(1-\frac{1-c}{h}\right)^2,\qquad
 \Delta\ \ge\ |sc(1-2s^2/h)|.                                 \tag{9}
$$
The latter quantity is the absolute shift of the left-group probability from $1/2$. At fixed $0<\theta<\pi/4$, $e\to0$ as $h$ grows but this shift tends to $sc>0$. As $\theta\downarrow0$ its ratio to $\sqrt{me}$ tends to $1/\sqrt2$ uniformly for integers $h\ge1$. Taking $\theta<\pi/4$ keeps all early outcomes positive. Fragments encoding the label use $\lceil\log_2 m\rceil$ qubits, independent of the bank size.

## 5. The exact worst-case additivity error for every finite first alphabet

Fix $m\ge2$ and $0\le e\le1$. In the protected two-time geometry of §4, allow any finite dimension and any finite number of later outcomes. Here is an exact attained optimization for the largest value of (1). It also applies if every earlier label must have conditional error $e$, the later outcome must have perfect records, and arbitrarily many mutually disjoint copies of both readouts are requested.

Write $\mathbf 1$ for the all-ones column, $J=\mathbf 1\mathbf 1^\top$, $E=e_1e_1^\top$, and
$$
 A_S=\mathbf 1_S\mathbf 1_S^\top-\operatorname{diag}(\mathbf 1_S).
$$
Take one representative $S$ of each type specified by $1_{\{1\in S\}}$ and $k=|S\setminus\{1\}|=0,\ldots,m-1$, using the first $k$ indices after 1. There are $2m$ types. For each sign $\tau=\pm1$ form the real semidefinite program
$$
 \begin{split}
 B_\tau(m,e)=\max\ &\sum_S\operatorname{tr}(\tau A_S X_S),\qquad X_S\succeq0,\\
 &\sum_S\operatorname{tr}X_S=1,\qquad
 \sum_S\operatorname{tr}(J X_S)=1,\qquad
 \sum_S\operatorname{tr}(E X_S)=1-e .
 \end{split}                                                     \tag{10}
$$
**The sharp answer is $\max(B_+,B_-)$.** Its value can also be found using just three real scalar variables:
$$
 B_\tau(m,e)=\inf_{a,b,c}\big\{a+b+c(1-e):
 aI+bJ+cE-\tau A_S\succeq0\ \text{for every type }S\big\}.          \tag{11}
$$
Each constraint reduces to a matrix of order at most three and scalar signs. Compress onto $e_1$ and the normalized indicators of the selected and unselected indices other than 1, omitting empty groups. On their orthogonal complement only the within-group zero-sum directions remain, with eigenvalues $a+\tau$ for the selected group and $a$ for the other group, tested only when such directions exist. All these subspaces are invariant.

**Upper bound.** For a coarse event let $S_b$ comprise the early indices selected at later outcome $b$. In each sector $(j,b)$ take the real part of the Gram matrix of the $m$ vectors $Q_b R_j P_i\psi$. It is real positive semidefinite. Permute so that $j$ becomes 1 and $S_b$ takes its representative form. Sum the resulting matrices of each type. Completeness gives the trace constraint. The sum of all entries is one by summing the early projectors before taking norms. The distinguished entries sum to the correct readout probability. The signed discrepancy is precisely the objective.

**Attainment.** Feasibility for any $e$ follows from one diagonal matrix with weights $1-e,e$ on the first two positions, and the feasible set is compact. For every feasible collection distribute each $X_S$ over all $m!$ permutations $\pi$ as $\Pi X_S\Pi^\top/m!$. Give that block the early readout $j=\pi(1)$, selected set $\pi S$ and a distinct later label $b=(S,\pi)$. Realize its positive matrix as a Gram matrix in a separate orthogonal sector and assemble each of the $m$ columns across all sectors into a vector $u_i$. Their joint Gram matrix is permutation invariant, with trace one and sum of entries one. Hence it is $I/m$. This use of permutations only constructs an attaining experiment. No symmetry was required of the input experiments.

Take initial state $\sum_i u_i$ and early projectors onto the lines of the $u_i$, assigning the unused orthogonal complement to one projector. Then $P_i\psi=u_i$. The later PVM consists of the sector projections. The early readout groups sectors by $j$. It commutes with the later PVM, has error $e$ averaged and conditional on every early index by symmetry, and both labels can be coherently copied in one common basis into any finite number of separate blank registers after the events. Since the copying unitary can be controlled by the sectors, the transported later PVM misses the early copies. The selected event has the requested signed discrepancy. This proves exactness of (10). A later fragment may have to encode a large finite alphabet, and the construction imposes no resource bound on system dimension.

**Dual equality.** Weak duality follows by taking traces. For the reverse direction take the cone of triples of constraint values and a fourth coordinate bounded above by the objective, obtained from arbitrary positive semidefinite blocks. It is closed because a bounded trace bounds all blocks. Separate $(1,1,1-e,B_\tau+\epsilon)$ from this closed convex cone, with the linear functional positive on the point and nonpositive on the cone. Its fourth coefficient is nonnegative by downward closure and cannot vanish by feasibility of the triple. Normalize it to one and write the other coefficients as $-a,-b,-c$. Testing on each rank-one block gives exactly (11) with objective less than $B_\tau+\epsilon$. Take $\epsilon\downarrow0$. This works also at $e=0,1$.

**Example and caution.** For $m=4$, $e=3/4$, put all weight on $S=\{1,2,3\}$ with $X_S=vv^\top$, $v=(1,1,1,-1)^\top/2$. This gives $3/2$. For the positive sign $(a,b,c)=(1,1/2,0)$ certifies the upper bound. For $k'=|S|=1,2,3$ the block on the two group indicators of $S,S^c$ has diagonals $2-k'/2,1+(4-k')/2$ and off-diagonal $\sqrt{k'(4-k')}/2$, with determinant $(k'-3)(k'-4)/2$. The empty and full sets follow directly. The negative discrepancy is at most one. Values above one are possible for **failure of additivity** since the norm square of a coherently added set of chains need not be a probability in an inconsistent family. The example concerns a specified decoder, with no claim of small error there.

The upper-bound argument also applies to any normalized array of $m$ histories with squared norms summing to one, sum of vectors of norm one, and joint record error $e$. Use a single trivial later outcome in that argument. Thus (10) supplies a general optional refinement of (6) by maximizing over $0\le e\le\min(1,D^2)$. Attainment was proved for the unrestricted two-time problem.

## 6. Scope of the conclusion

The criterion at the start applies whether or not any readouts exist. Equations (3)–(6) give a sufficient condition from fragment records and the dynamics for any finite number of interleaving families. Equations (7)–(9) identify sharp error behavior in the two-time case. Equations (10) and (11) give its exact extremum at every alphabet size. The counterexamples concern preservation of the prescribed historical events. If only vectors on the given state must be represented, disjoint perfect records always give such a representation, as in §1. If the requirement is a simultaneous eigenstate decomposition for **every** readout in possibly overlapping banks, extra conditions on those readouts enter. The present proof needs commuting choices as specified in §3. Small errors bound approximate additivity and the Gram matrix for the actual projectors. They do not in general imply exact decoherence or the existence of nearby commuting replacements.
