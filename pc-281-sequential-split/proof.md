# Round-dependent time-ordered locality for entangled two-qubit Werner states

Denis Titov · Independent researcher · [PC-281](https://openrsi.foundation/openrsi-physics/#commons/p/PC-281)

**Theorem.** Write $\rho_v=v|\psi^-\rangle\langle\psi^-|+(1-v)I_4/4$ and $\tau=73/273$. Suppose Alice has at most $n\ge1$ rounds, with arbitrary finite menus, finite outcomes, adaptive local instruments and finite-dimensional quantum memories. Bob may have any finite number of rounds of the same kind. The full sequential behavior is time-ordered local if
$$
                         0\le v\le v_n=\frac{1}{3-\tau^{n-1}}.           \tag{1}
$$
Interchange the parties freely. The displayed thresholds are sufficient, with no optimality claim. One copy and no communication are used.

Consequently every Werner state through $v_2=273/746$ remains Bell-local after any pair of local filters with nonzero joint success probability, with arbitrary finite POVMs after success. On $(1/3,273/746]$ the states are entangled. Any time-ordered violation for a state in that interval needs at least three rounds on **each** side. This covers the whole $0.3636$ interval of [Hirsch et al., end of Section 2 and Fig. 2](https://arxiv.org/abs/1606.02215), and also exceeds the different number $0.3656$ printed near their Theorem 1. Their filter-dependent construction leaves Alice's sequential problem in Section 3. My result specifies one probability law before either party chooses the first instrument. I use the causality notion of [Gallego et al.](https://arxiv.org/abs/1308.0477). The maximally entangled state convention in Hirsch et al. is equivalent by a fixed local unitary.

## 1. Prefix effects and densities

Pull each transcript effect back to the initial qubit by the adjoints of the local completely positive maps in reverse order, starting with the final identity. For a prefix this gives $a(I+u\cdot\sigma)$ with $a\ge0$, $|u|\le1$. For every available next setting its children sum to it. Writing $p_i=a_i/a$ at a positive parent gives $u=\sum p_i u_i$. The root is $(a,u)=(1,0)$. Zero effects have zero descendants. Local ancillary inputs are absorbed in the maps.

Draw one uniform unit vector $X$ on the sphere. The aim on Alice's side is a density $P$ for each positive prefix, such that its conditional probability given $X$ is $aP(X)$, with
$$
 P\ge0,\quad \mathbb E P=1,\quad \mathbb E XP=v u,\quad \sum_i p_i P_i=P
$$
for each next setting. Then choose child $i$ with probability $p_i P_i(X)/P(X)$, assigning a fixed normalized law at null parents. These are causal kernels because each decomposition depends only on the prefix and current choice. From a zero-density parent every child of positive weight has density zero almost everywhere. All null exceptions can be removed simultaneously for finite menus.

Bob uses the actual instrument sequence on the hidden qubit $(I-X\cdot\sigma)/2$. For Bob's effect $c(I+w'\cdot\sigma)$ the conditional probability is $c(1-w'\cdot X)$. Averaging the product gives $ac(1-vu\cdot w')$, the entire Werner table. A continuous hidden law is equivalent here to a finite mixture of deterministic local causal trees: conditionally sample all rows at all local histories in advance, and integrate the resulting weights on the finite set of tree pairs.

## 2. Initialization

At visibility $1/2$, any first POVM has densities $J_i$ with $\sum p_i J_i=1$ and $\mathbb E X J_i=u_i/2$. This is the qubit steering fact proved by [Zhang and Chitambar](https://arxiv.org/abs/2309.09960) and [Renner](https://arxiv.org/abs/2309.12290). For completeness the following is the support argument in [Goel, Remark 6.1](https://hexagonmath.org/pdf/2612.01720v1#page=18). Test the array $(p_i,p_i u_i/2)$ against coefficients $(t_i,w_i)$. Its value is at most $\min_y\max_i(t_i+|w_i-y|/2)$. Subtract a minimizing center from the vectors and that minimum from the scalars. The active labels then give $r_i(n_i\cdot X-1/2)$ for unit directions surrounding zero, unless one active vector vanishes and the desired lower bound is immediate. The balance follows by a strict separating direction argument at the minimum. Assign each spherical point to a maximizing $n_i\cdot X$. Each cell is inside its hemisphere by balance. Its sections along meridians from $n_i$ are initial intervals of angle $\theta\le\pi/2$, hence have mean projection $(1+\cos\theta)/2\ge1/2$. This proves that the support function of all spherical probability kernels dominates the target. The moment images form a compact convex set by weak-star compactness, so separation gives kernels. Divide the individual kernels by $p_i$ to get the stated densities. Zero weights can be discarded.

Write $L_u=1+u\cdot X$. Set $v=v_n$ and
$$
 A_j=3v(1-\tau^{n-j}),\qquad 1\le j\le n .
$$
Then $1\ge A_1=3-6v\ge A_2\ge\cdots\ge A_n=0$ (for $n=1$ only $A_1=0$ is needed). At the first split take
$P_i=A_1 L_{u_i}+(1-A_1)J_i$.
These average to one, have means $v u_i$, and dominate $A_1 L_{u_i}$.

## 3. Every later instrument choice

At depth $j$ assume $P\ge A_j L_u$. For **each** allowed refinement use the [refinement lemma](split.md) with $w=91/200$. Define
$$
 P_i=(P-A_j L_u)+A_{j+1}L_{u_i}+(A_j-A_{j+1})D_i .
$$
All terms are nonnegative. The densities integrate to one and average to $P$ pointwise. The coefficient of $u_i$ in their mean is
$$
 A_{j+1}/3+(A_j-A_{j+1})w=v ,
$$
by $\tau=(w-1/3)/w$. The coefficient of $u$ vanishes by the same identity. Thus the full induction hypothesis holds with $A_{j+1}$. The unchanged residual depends on the path already taken. No dependence on the next setting enters the parent. Short branches may be padded by trivial instruments. Mixing with the product state gives every lower visibility.

To see the filtering assertion, combine any sequence along a chosen preliminary branch into a single trace-nonincreasing completely positive map and complete it to an instrument using a failure outcome. For each party fix this instrument as the first round, and select the final measurements in the second. Conditioning the local model on both successes reweights the hidden law independently of the final choices by causality. This works for arbitrary output dimensions and also for success maps with several Kraus operators. For entanglement, partial transposition gives eigenvalue $(1-3v)/4<0$ above $1/3$.

There is a real limit to this argument. At fixed $v>1/3$, feasibility of this particular reserve schedule requires $A_1\ge3v(1-\tau^{n-1})$ if one uses the same inequality and allows any nonnegative final reserve. Its initial mixture cannot supply this indefinitely. Thus the proof does not give one entangled Werner state local at all depths. It also does not exhibit a sequential violation or rule out a witness for PC-281 among other states.
