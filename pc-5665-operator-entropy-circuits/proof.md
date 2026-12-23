# PC-5665. Crossing ranks and a strictly local logarithmic drive

## 1. Statements

Group every site and its copy together. Use normalized Hilbert-Schmidt norm and entropy in bits. For any fixed time first take a box containing the entire causal cone, then send its boundary to infinity. The cut is a fixed plane, with all sites on the plane assigned to the same designated side. Time counts circuit periods in Part I and elementary layers in Part II.

* In the finite-range integrable collision family in Part I, $d\ge2$, every fixed local observable has $S(t)=\kappa t+O(1)$. An explicit prescription for $\kappa$ uses finite matrices of Laurent polynomials. It accounts for whole families of overlapping collisions, multiple flips and arbitrary cut angle.
* In the nonperiodic interacting localized drive in Part II, $d\ge1$, all fixed local observables have $S(t)=O((\log t)^d)$. For a single central spin flip,
$$
S(t)=\frac{2^{d-1}}{d!}r^d+O(r^{d-1}),\qquad
36r+(2d-1)\log_2 r=\log_2 t+O(1).
$$
In particular in the chain,
$$
S(t)=\frac{\log_2 t-\log_2\log_2 t}{36}+O(1).
$$
These are all-time asymptotics in the stated models and give $o(t^d)$ in their respective dimensions. The drive is deliberately scheduled. Its localization properties are proved below. A static disordered Hamiltonian, an open phase under perturbations and a universal logarithmic law are outside the claims.

## 2. Part I. Collision gas

Use a fixed finite number of qubit flavors at every lattice site with velocities in $\{0,e_1,\ldots,e_d\}$. In one period first apply a diagonal sign $(-1)^F$ on computational configurations. Here $F$ is the binary sum over lattice translates of a fixed finite list of monomials of degree three. Each uses three bits of distinct velocities, at fixed offsets from a common center. Then stream each flavor by its velocity. Use nonempty interactions, for example the terms in Section 3, and one can also include triples involving every direction. Streaming can be implemented by appending a noninteracting inverse-moving partner per moving flavor and swapping first on-site then across the designated neighbor bonds. These are distinguishable registers and the two swaps move the two registers in opposite directions. A fixed finite coloring implements all the local phases. The constant range is independent of time and volume.

Integrability here means exact ballistic advection of the occupations with explicitly summable collision phases, and commuting local conservation laws. For each flavor, sums of translates of every fixed occupation pattern of that flavor are conserved. For instance products of two occupation $Z$'s at distinct separations give independent translation sums by Pauli orthogonality. In the occupation basis the full amplitude is the product of the specified many-body signs along free trajectories, with no computational-basis diffusion. The cubic gates entangle superpositions, and the derivative of the scattering phase couples other moving bits. There is no assumption of a general classification of integrable circuits.

### Reduction to finite binary ranks

Fix an operator $O$ on $h$ bits with $2^{-h}\operatorname{tr}(O^\dagger O)=1$. Include every bit in its finite support register. With $\xi$ the input and $\xi\oplus m$ the output in that register, put

$$
p_m=2^{-h}\sum_\xi |O_{\xi\oplus m,\xi}|^2.
$$

Pull the register back by free streaming. Only those $h$ bits can differ between the two copies. Project on their input values and masks, locally on the two sides of the cut. The resulting average pure-state entanglement differs from the original by at most $2h$ bits. Indeed one side's local measurement preserves the opposite marginal on average. Concavity and the entropy of a mixture bound its entropy decrease between zero and the outcome entropy. Apply this twice, conditioning on earlier outcomes. The total probabilities of the masks are $p_m$, independent of time.

Conditionally the remaining input bits are uniform, coherently copied on-site, with phase the difference of the accumulated sign polynomials before and after the flips. Work modulo two. Each cubic difference is quadratic or lower. Its quadratic terms are precisely those linear in one flip, even for simultaneous flips. Substitution of fixed input values or deletion of the corresponding rows and columns changes ranks by only $O(h)$. Within-side phases and linear terms do not affect entanglement. Across the cut the sign is $(-1)^{u^T M v}$ for a binary matrix $M$. Orthogonality of binary characters gives a flat spectrum with $2^{\operatorname{rank} M}$ nonzero weights, since equal rows of the sign table correspond to equal $M^Tu$, all occurring equally often. Thus we need the binary crossing rank for each mask, up to bounded errors.

### A finite algorithm for the slope

For a flipped final flavor $a$ at $x$ use each incident monomial with offsets $\delta_a,\delta_b,\delta_c$. At step $j=0,\ldots,t-1$ it supplies an edge between flavor $b$ at

$$
x-tv_a+\delta_b-\delta_a+j(v_a-v_b)
$$

and flavor $c$ with the analogous formula. Skip noninteracting partners. Count multiplicities modulo two.

1. Group contributions by the **velocity** $v_a$. For each target flavor $b$, identify tracks whose constant offsets differ by an integer multiple of $v_a-v_b$. Use one representative and shift the index by that integer. These are bounded changes of the end ranges. Different groups can share only $O(1)$ target bits. Indeed for a common target their directions are linearly independent because any three distinct velocities in the specified set are affinely independent. Remove those exceptional rows or columns at bounded rank cost. Within a group distinct tracks on a given flavor are disjoint after identification.
2. On $0<u=j/t<1$ split at the isolated zeros of the finitely many affine functions
$$
\nu\cdot[-v_a+u(v_a-v_b)]
$$
for plane normal $\nu$. If a function is identically zero, use the representative's offset and the actual plane convention. On each open interval all track sides are constant up to a bounded number of indices at the ends, as fixed offsets shift a transverse crossing by only $O(1)$ indices. Drop those indices and all bounded shifts across interval boundaries. There are $O(1)$ such rows and columns, with constants allowed to depend on the fixed cut. For tangencies a shift along the track cannot change its side.
3. Form the rectangular matrix $K(z)$ of this interval with one row per left track, one column per right track and the sum of $z^k$ in each entry for all edges from row index $i$ to column index $i+k$. Use binary coefficients and ignore internal edges. Multiply the rank over $\mathbb F_2(z)$ by the interval length. Sum over groups and intervals and average over the masks with weights $p_m$. This is $\kappa$.

Indeed the finite block of $n$ consecutive indices has rank $nq+O(1)$ for $q=\operatorname{rank}_{\mathbb F_2(z)}K$. On doubly infinite sequences of finite support convolution is Laurent multiplication, up to reversing $z$. A nonzero size-$q$ minor gives injection on any $n$ input positions of its $q$ columns. Cropping the output loses only boundedly many boundary rows. Conversely choose a rational kernel basis and clear denominators. Its polynomial vectors and all shifts fitting in the interval give at least $(\#\mathrm{columns}-q)(n-O(1))$ independent kernel vectors by rational independence. These bounds also cover the zero and full ranks. Finite sections have $n=t$ times interval length up to bounded error. This proves Part I, including masks of zero slope.

## 3. Example with a rank loss

Take a stationary $A$, two flavors $B_u$ moving along $e_1$ and two $C_v$ along $e_2$, with $u,v\in\{0,1\}$. Include all four products $A(x)B_u(x)C_v(x-(u+v)e_2)$ in the translated sign. For $X_A(0)$ and normal $e_1-e_2$, apart from endpoints the $B$ and $C$ tracks are separated. The crossing symbol up to transposition or inversion is

$$
\begin{pmatrix}1&z\\ z&z^2\end{pmatrix}.
$$

Four sets of edges give normal rank one, hence $S(t)=t+O(1)$. Keeping only the two diagonal entries gives rank two. The difference persists at positive density. A local diagonal occupation has zero slope in either case.

## 4. Part II. A localized, strictly finite-range drive

There are two qubits $A,B$ at each site in $\mathbb Z^d$. The following is a deterministic circuit with a time-dependent schedule. There is no increasing gate range. Each elementary layer has unit duration, and no layer is inserted for waiting. For $r=1,2,\ldots$ use all offsets $v$ with $\|v\|_1=r$, taking one representative per sign pair. For each offset use every center $x$. The **completed** effect at a center is

$$
\exp\left[i\frac{\pi}{8} Z^A_x Z^B_{x-v}Z^B_{x+v}\right].
$$

Process offsets in a fixed order, and for each offset process all residue classes of centers modulo $2r+1$ in each coordinate, one class at a time. Same-class centers have disjoint radius-$r$ balls. For each class repeat simultaneously $2^{32r}$ times a word for the displayed rotation with angle replaced by $\theta_r=\pi/(8\cdot 2^{32r})$. We call one such word an increment. Every completed increment is diagonal, and the small angles and the schedule matter. The large-distance phases are generated by the following local pulses.

### Exact word and cost

For anticommuting Hermitian Pauli strings $P,Q$, put $b=\arcsin(1/64)$,
$$
a=\tfrac12\arcsin(64\sin\theta),\qquad
2\delta=\arg(\cos b+i\sin b\cos(2a)).
$$
Conjugation rotates $Q$ to $Q\cos(2a)+iPQ\sin(2a)$. Thus
$$
e^{-i\delta Q}e^{iaP}e^{ibQ}e^{-iaP}e^{-i\delta Q}
=e^{i\theta(iPQ)} .
$$
The outside rotations cancel the argument of the scalar and $Q$ part, leaving modulus $\cos\theta$. The anticommuting part passes through the sandwich unchanged. In the small range used here $|a|\le64|\theta|$, $|\delta|\le b$.

To transport an endpoint from $j$ to adjacent $k$, start with $P=R Z_j$, where $R$ is disjoint from these two sites' active $B$ qubits. Use $Q=Y_j X_k$, giving $iPQ=R X_j X_k$, and next $Q'=-X_j Y_k$ giving $R Z_k$. All moving endpoint pulses are on $B$. Start both endpoints on opposite first neighbors of $x$, using a range-two diagonal three-spin gate including $A_x$. Follow any coordinate-monotone shortest path to $x+v$ and its reflection to $x-v$, transporting first one endpoint then the other. The paths share only the center and do not visit it again. The number of recursive extensions is $k=4(r-1)$. Use the identity recursively and reverse words exactly for inverses. Starting with depth one, the recurrence $D_k=2D_{k-1}+3$ gives $D_k=4\cdot 2^k-3$. All required angles on recursively synthesized strings have magnitude at most $64^k\theta_r\le 2^{-8r}$, which also verifies the small-angle regime by induction. The $Q$ pulses need only nearest-neighbor gates.

### Localization including unfinished words

Write the actual propagator after any elementary layer as $U(t)=V(t)D(t)$, with $D(t)$ the product of completed increments and $V(t)$ the unfinished word on disjoint active balls. All $Z^A$ commute exactly throughout. At every increment endpoint all $Z^A,Z^B$ are conserved by the accumulated unitary, forming a complete commuting set. We next bound spatial tails uniformly also inside a word.

In a prefix of the recursive word, at each level at most one child is unfinished. Replace each finished child by its exact string rotation, stopping at that level for that child. The same rule applies to inverse words. There are at most two such rotations per level and at most one unfinished branch. Treat the base three-spin gate in the same way. Removing these rotations from one active block changes its unitary in operator norm by $O(r2^{-8r})$, by telescoping. All remaining gates act on $B$ only. Each path bond enters at most two extension levels, each with at most three pulses, all of angle magnitude at most $b$. This counting is for the compressed prefix, so no exponential number of pulses occurs in the estimate.

For precision, conjugate a one-site observable of norm one by this remaining circuit. Expand each gate's conjugation as identity plus a superoperator of induced norm at most $2b$. Nonvanishing choices of the latter terms must form a connected union of bonds growing from the site, since an error superoperator on disjoint support annihilates the current observable. Each path is simple. Per included bond, the summed weight of nonempty choices is at most $q=e^{12b}-1<1$. At most $j+1$ intervals of $j$ bonds contain the starting site on that path. Hence the sum of terms reaching distance at least $R$ is bounded by $\sum_{j\ge R}(j+1)q^j$. The discarded rotations cost $O(r2^{-8r})$ in this adjoint estimate and have no effect outside distance $2r$. Thus the latter error also admits an exponential tail in $R$ (one can use the full block if $R>2r$). This works for both adjoint directions and any time. One-site estimates extend to a fixed finite set by product expansion. In particular the transported complete commuting integrals $U(t)Z_jU(t)^\dagger=V(t)Z_jV(t)^\dagger$ are uniformly localized, and exactly undressed after every increment.

For any interval $s\le t$, between the two localized endpoint transformations there is just the commuting product $D(t)D(s)^\dagger$. A single-site operator sees only completed diagonal increments directly touching it. At most $t-s$ such increments finish on that site, each of radius $r$ with angle at most a constant times $2^{-32r}$. Omitting interactions crossing distance $R$ costs at most $O((t-s)2^{-16R})$ for a one-site input. For an operator on a ball this bound gains at most its volume when measuring the distance from the ball. These estimates give a logarithmic influence cone: for example truncate the first endpoint action to radius $R/3$, keep diagonal gates touching this support that extend by at most $R/3$, and truncate the last endpoint action to the remaining margin. For the last truncation, approximate support by averaging over on-site unitaries outside the final ball. The norm error is at most the sum of their commutator bounds, obtained by pulling each outside unitary back through the inverse endpoint transformation and using its one-site tail. Polynomial factors in $R$ can be absorbed by smaller exponential rates. This establishes dynamical localization of the integrals and logarithmic spreading of general observables in the sense specified here, without assuming stability to perturbations.

## 5. Entropy at all times

At stage $r$, any fixed local observable after $V(t)$ involves a bounded number of disjoint active blocks touching its support. Commutativity means only diagonal increments intersecting that enlarged support can affect it. The exact support after $D(t)$ thus fits within a fixed multiple of radius $r$, giving an $O(r^d)$ bound in bits on the doubled space.

For $X^A_0$ removing $V(t)$ costs $O(r2^{-8r})$ in operator norm. Indeed all the remaining $B$-only pulses commute with this operator and only a block centered at the origin can involve that $A$ spin. The normalized vector norm difference is at most the operator norm error. Both operators are supported in the same $O(r^d)$-site box after diagonal conjugation. By finite-dimensional entropy continuity (trace distance at most the vector error $\epsilon$, entropy difference at most $\epsilon\log_2(\dim)+h_2(\epsilon)$ for small $\epsilon$), this changes the entropy by $o(1)$.

Only diagonal phases centered at the origin affect the flip. Condition on the two raising/lowering branches there at an entropy cost at most one bit, as in Part I. Each completed offset gives a diagonal two-site phase with angle $\pm\pi/4$ on the pair $-v,v$. Its normalized operator Schmidt weights are $\cos^2(\pi/4),\sin^2(\pi/4)$ on a split pair, contributing one bit. Distinct pairs use disjoint bits. At most one offset at the origin is incomplete in the diagonal product. All radii below $r$ are complete and the current shell contains $O(r^{d-1})$ offsets. The number of integer points in the radius-$r$ cross-polytope is $\sum_{k=0}^d 2^k {d\choose k}{r\choose k}$ by signs and positive compositions. Of the antipodal pairs, only $O(r^{d-1})$ fail to split, as one coordinate is confined to a bounded interval given the others in a fixed-width slab about the plane. This proves the stated coefficient of $r^d$.

Finally, the stage duration is the number of offset pairs of length $r$, times $(2r+1)^d$, times $2^{32r}D_{4(r-1)}$. It is $\Theta(r^{2d-1}2^{36r})$. The sum through the preceding stage and the sum through the current one have the same order as $r\to\infty$, so the expression for $\log_2 t$ holds even during individual pulses. Inverting it in $d=1$ yields the asserted logarithm with the log-log correction. The coefficient depends on the schedule. For example changing the repetition exponent while reducing the incremental angle accordingly changes the clock law. The result is an existence test under the local-circuit option of the question.

See [comparisons and internal review](review.md).

## 6. Variation of the drive

The localized example admits spatial and temporal disorder within the pulse construction. Allow the total target angle for each $(x,v)$ to be any $\phi_{x,v}\in[\pi/16,3\pi/16]$, implemented by equal increments for that pair. Allow the common number of repetitions for each offset and center color independently to be any integer in $[2^{32r},2^{32r+1}]$. All words for one increment in a class have the same depth. The bounds on the angles, the compressed prefix, spatial tails and total stage duration still hold with uniform constants. Replace the one-bit count by a sum of $h_2(\sin^2(2\phi_{0,v}))$ over completed split pairs. Each summand is bounded below by a positive constant, and at most one pair at the origin is incomplete. Hence the order $\Theta((\log t)^d)$ for the flip holds for every such choice, including disorder, and the leading coefficient is multiplied by the limiting average of these weights over split pairs in growing balls whenever that limit exists. For constant angle one obtains that factor with the same $O(r^{d-1})$ remainder as before.

This is robustness within a family of exactly synthesized pulses. Uncontrolled perturbations of individual gates could break the echo cancellations.
