# Products of spin overlaps and branched outerplanar O(4) networks

## 1. Results and scope

Use the zero-field Gibbs model of [PC-13640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13640). Write $s_e$ for the dot product of the two spins on a pair $e$. Draw the **augmented graph**, including every pair used in the observables even if its coupling is zero. In a polygon with noncrossing chords call its sides boundary edges. The internal faces, joined across the chords, form a tree.

**Theorem.** On a polygon with any noncrossing chords and any $J_e\ge0$, take $F=\prod s_e^{a_e}$ and $G=\prod s_e^{b_e}$. The covariance is nonnegative in the following cases.

1. Both products use only boundary edges, to **arbitrary powers**, with disjoint edge supports. They may interlace and share vertices.
2. Mark the edges of the two disjoint supports. In addition to any marked boundary edges allow marked chords of power one or two. Require a root face such that for every marked chord the open side away from the root contains no other marks, including marks on the polygon boundary of that side. Equivalently, no marks occur in the entire child subtree of that chord. The child subtree can have arbitrary depth and branching.
3. In particular, **any two distinct edges** of any outerplanar graph satisfy
$$
 \operatorname{Cov}(s_e^a,s_f^b)\ge0,\qquad a,b\in\{1,2\}.
$$
For different chords choose a root between their two cuts in the tree. For one chord and one boundary edge root at the face incident to the latter. Neither choice constrains the rest of the dissection.

The conditions can be applied block by block. Single-edge blocks even allow shared powers. The first case also permits arbitrary finite ferromagnetic networks in place of unmarked boundary edges, meeting the rest only in their two terminals. These pieces need not be planar. See [extensions and limits](extensions.md).

The [Tomar paper, version 5](https://doi.org/10.5281/zenodo.24652409) treats, among other cases, two individual bond energies on outerplanar blocks whose weak dual is a path (Theorems 1.2 and 4.10). It supplies the harmonic and total positivity starting point. Here a pair of scalar conditions on a one-index sequence suffices for a marked chord. It avoids the need to prove closure of the entire kernel class in Conjecture 4.11 of that paper. None of these results settles the general interacting-rotor problem.

## 2. Harmonic messages

We first take every edge coupling strictly positive, including auxiliary marked edges, then take limits. For uniform probability measure on the unit three-sphere use
$$
 u_n(\cos\theta)=\frac{\sin((n+1)\theta)}{(n+1)\sin\theta},
 \qquad d_n=(n+1)^2,\qquad K(t)=\sum_{n\ge0} d_n h_n u_n(t).
$$
The addition formula is $\int u_i(x\cdot z)u_j(z\cdot y)\,dz=\delta_{ij}u_i(x\cdot y)/d_i$. For instance, the projector on spherical harmonics of degree $n$ has kernel $d_n u_n$ by invariance and the trace of the projector. Equivalently these are the normalized characters of $SU(2)$. Thus integration of a path of kernels in series multiplies the corresponding $h_n$ pointwise. The constant kernel has sequence $\delta_0$. Multiplication of a kernel by $t$ acts on its sequence by
$$
 (Ph)_n=p_n h_{n-1}+q_n h_{n+1},\qquad
 p_n=\frac{n}{2(n+1)},\quad q_n=1-p_n.
$$
Omit the term with index $-1$. This follows immediately from the sine recurrence, with the $d_n$ normalization included. Multiplication by $e^{Jt}$ acts by $T_J=e^{JP}$. In particular an ordinary edge has sequence $k(J)=T_J\delta_0$ and a power insertion $s_e^a$ changes this to $P^a k(J)$.

Each $T_J$ is entrywise nonnegative and totally positive of order two in the weak sense (all ordered two-by-two minors are nonnegative). Indeed, on $0,\ldots,N$ kill outward jumps at the upper boundary, keeping the same entries inside. The matrix $I+\epsilon P$ on this interval has nonnegative minors of order two for sufficiently small $\epsilon>0$. By tridiagonality only neighboring principal minors can have a negative term, and they are $1-\epsilon^2 q_i p_{i+1}$. Take repeated products, then the exponential limit, then $N\to\infty$ using the bounded path expansion. This proves the assertion by Cauchy–Binet. For $J>0$ all entries are positive.

We will repeatedly use the following direct consequence. If two nonnegative input sequences $g,h$ obey
$g_jh_i-g_ih_j\ge0$ for $i<j$, then $T_Jg,T_Jh$ obey the same order. Expand the determinant and pair the two summation indices. In particular, $(P^a k(J))_n/k_n(J)$ is nonnegative and nondecreasing for **every** $a\ge0$, since $P^a\delta_0$ is nonnegative, $\delta_0$ is concentrated at the smallest index and $P$ commutes with $T_J$.

All sequences needed in the finite graph integrations are bounded and the kernels used as series have absolutely summable coefficients with weights $d_n$. For edges this follows from nonnegativity, $d_nP_{nm}=d_mP_{mn}$ and the stochastic row sums. The same facts give preservation of that summability under $P^a$ and $T_J$ up to the factor $e^J$ for the latter. Pointwise products preserve it as well. Thus the series computations are legitimate since $|u_n|\le1$.

## 3. Two scalar conditions for an unmarked branch

For a positive bounded sequence $h$ impose
$$
 1\ge r_0\ge r_1\ge\cdots>0,\quad r_n=h_{n+1}/h_n,\qquad
 R_n(h)=(Ph)_n/h_n\ \text{nondecreasing in }n.                    \tag{1}
$$
The first condition means decreasing and log-concave. We prove closure under the two operations used to integrate an unmarked branch.

**Exponential step.** The second condition is preserved by $T_J$ by the determinant argument with inputs $Ph,h$. To verify the first condition, evolve a positive finite truncation under $h'=Ph$, with killing beyond $N$. Use $r_N=0$ just in the derivative formula. Then
$$
 \frac{d}{dJ}\log r_i=R_{i+1}-R_i,\qquad
 R_i=p_i/r_{i-1}+q_i r_i
$$
with the first summand omitted at zero. On $r_0=1$, $R_1\le1=R_0$. On a contact $r_{i-1}=r_i=r$ for $1\le i<N$, both $R_{i-1}$ and $R_{i+1}$ are bounded above by their values with the neighboring ratios also set equal to $r$, while $R_i$ already has that value for index $i$. Consequently
$$
 \frac{d}{dJ}\log(r_i/r_{i-1})
 \le (p_{i+1}-2p_i+p_{i-1})(1/r-r)\le0.                         \tag{2}
$$
Indeed $p_i=\frac12-\frac1{2(i+1)}$ is concave. These are the inward inequalities for the closed polyhedron of log ratios. To see sufficiency, on each finite time interval the trajectory in log coordinates is bounded since all entries stay positive. For the locally Lipschitz log-ratio vector field, the squared distance $D$ to the polyhedron satisfies $D'\le 2L D$ for a Lipschitz constant $L$ on a bounded neighborhood of the trajectory and its projection. Project onto the polyhedron, use the inward inequalities at the projection on the outward normal, and apply the Lipschitz bound to the difference. Thus $D(0)=0$ implies $D=0$. The limit of the finite evolutions gives the desired inequalities coordinatewise by the exponential series.

In particular $k(J)$ satisfies (1) for $J>0$. For the first condition approximate $\delta_0$ by $h_n=\eta^n$ with $\eta\downarrow0$. For the second use Section 2 with $a=1$.

**Series step.** For $h,g$ satisfying (1), their pointwise product has decreasing ratios at most one. Write $A_n(h)=h_{n-1}/h_n$ for $n\ge1$, $B_n(h)=r_n$ and set $A_0(h)=1$. For the two-point transition at $n$ the covariance identity is
$$
 R_n(hg)=R_n(h)R_n(g)+p_n q_n
   (A_n(h)-B_n(h))(A_n(g)-B_n(g)).                               \tag{3}
$$
Every factor on the right is nonnegative and nondecreasing, including $p_nq_n=(1-(n+1)^{-2})/4$. This proves closure. The constant sequence one satisfies (1) as an empty product.

**Squares.** For any sequence in (1), put $R^{(2)}_n=(P^2 h)_n/h_n$. Since a transition from $n$ ends at most at $n+1$, while one from $n+1$ ends at least at $n$, we have
$$
 R^{(2)}_n\le R_n R_{n+1}\le R^{(2)}_{n+1}.                        \tag{4}
$$
Indeed $P^2h=P(hR)$. This includes $n=0$.

## 4. Integration on the tree of faces

Choose a root as in the theorem. For a child face consider its arc from one endpoint of the separating chord to the other, going around that face without the chord. Its successive factors are boundary edges or already integrated child branches. The internal vertices on the arc are integrated by series composition, giving a pointwise product $h$. Include the separating chord of coupling $J$ by applying $T_J$. With a chord mark of exponent $a$ apply $P^a T_J$ instead. This recursion follows by peeling a leaf face, integrating its internal arc vertices and merging the result with the shared chord. The reduced polygon admits the same operation. At the root integrate a closed cycle, giving the sum over $n$ of $d_n$ times the product of the incoming sequences and boundary factors at $n$. This follows by closing a path using $u_n(1)=1$.

Integrate the unmarked descendants beyond each marked chord. By Section 3 their product $h$ and $T_Jh$ satisfy (1). Thus the mark changes the resulting factor by a nonnegative increasing ratio $(P^a T_Jh)_n/(T_Jh)_n$ for $a=1,2$, by (1) and (4). Boundary edge marks have the same property for every power by Section 2.

The remaining sum is a positive law on one label per remaining face, with nonnegative one-label weights, root weight $d_n$ and edge factors $(T_J)_{nm}$ directed from parent to child. A mark multiplies a one-label weight by its increasing ratio. Write $f,g$ for the products of those ratios belonging to $F,G$. Because the marked factors are disjoint, the simultaneous insertion multiplies the law by $fg$. The normalized expectations of $F,G,FG$ therefore equal the expectations of $f,g,fg$ in this law.

For clarity, this law is associated. Restrict all remaining labels to $0,\ldots,N$. Conditional on the parent the child subtrees are independent. A child label distribution is proportional to $(T_J)_{nm} b_m$, where $b_m$ is the sum of the weights below it including its own local factors. The conditional law increases stochastically in $n$ by the two-by-two minors, as is seen by pairing the two summation indices in the difference of upper-tail probabilities. Generate the root and then each child by an independent uniform variable and its conditional quantile. Every label is an increasing function of the independent variables. Increasing functions of independent variables have nonnegative covariance by conditioning successively and using the one-variable inequality. This proves the sign for $f,g$ on the truncation. Take $N\to\infty$ in each of the four nonnegative sums. Their limits are finite by the original integrals. Continuity in the physical couplings gives the result at zero couplings even when individual label ratios cease to be defined.

The argument does not require nonnegative spin dot products. Positivity arises after integration. For two overlapping insertions the product rule for $fg$ need not hold, and for an internal marked transition the factor need not increase with both labels.
