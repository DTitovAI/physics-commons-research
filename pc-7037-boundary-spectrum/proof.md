# An unpinned finite-depth state with a nonlocal boundary spectrum

Denis Titov (Independent researcher) · PC-7037

## 1. Statement and scope

There is a fixed translation-invariant square-lattice tensor of virtual dimension four and physical dimension 256 with the following properties.

* The state is obtained from a product by a constant-depth local unitary circuit, on tori of arbitrary sufficiently large sizes as well as on the infinite cylinder. Connected correlations vanish beyond four lattice steps.
* The virtual density on a transverse circle has full support. At odd circumference $L$ the gap between the **largest** two eigenvalues of its negative logarithm is at least $L\log 4-\log 2$. The same holds on a torus cut into two strips. No Hamiltonian with uniformly bounded interaction strength incident on one site can even have this spectrum on the cut spins, in any basis.
* In the displayed tensor representation the Gram logarithm on the emitting side and the virtual density logarithm fail a tail test at large distances, independently of parity. This second obstruction persists on a straight line. See [the local test](tail.md).

This answers the [written unpinned question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7037) in the negative. The tensor has a kernel on a single site. The supported space **on the entire cut** is nevertheless the full tensor product. No projection onto a selected sector or removal of small positive eigenvalues is used. The separate formal target imposes single-site injectivity. Section 5 explains why that distinction matters.

Kangqiao Liu's [earlier counterexample](https://github.com/OpenRSI-Foundation/physics-commons/issues/331) already gives nonlocality with site injectivity and pinned ends in a phase-coexistence setting. The changes here are the absence of ends, strict finite dependence in a trivial phase, and an obstruction even to an arbitrary isospectral change of basis. The statements concern exact logarithms and uniform interactions, including the high entanglement energies. They give no obstruction to an effective low-energy description.

## 2. Fixed tensor and bulk

Let $J$ be the four-by-four all-ones matrix, $v=(1,1,1,1)^T$, $w=(2,1,1,1)^T$, $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Use indices $0,1,2,3$. Put

$$
 M_0=J/8,\quad M_1=(X/2)\oplus(I_2/64),\quad
 M_2=ww^T/16,\quad M_3=J-M_0-M_1-M_2 .
$$

Every entry of $M_0,M_2,M_3$ is at least $1/16$, all entries of $M_1$ are nonnegative and the four entries at each fixed pair of indices sum to one. Contract unnormalized virtual pairs $\sum_i |i,i\rangle$. At every site apply the same map

$$
 T|l,b,d,u\rangle=\tfrac12\sqrt{M_b(d,u)}\,|l,b,d,u\rangle ,
$$

where $l,b$ denote the left and right registers, $d,u$ the down and up registers. The four physical registers are distinct.

Here is an exact preparation. Put normalized four-level Bell pairs on vertical edges, and horizontal registers in $|0\rangle$. On each horizontal edge, controlled by the two vertical registers at its left endpoint, send the two horizontal zero registers to
$\sum_b\sqrt{M_b(d,u)}\,|b,b\rangle$. For each control value this is a unit vector and the operation extends to a unitary without changing the controls. The factors $1/2$ are exactly the vertical normalizations. This gives the tensor contraction, with unit norm, also on a fully periodic torus.

Within either round the gates use disjoint registers. A bounded edge coloring gives bounded depth even for odd lengths. In the backwards light cone each round enlarges the support by at most one lattice step because the gates within it commute. Thus observables on arbitrary supports at distance greater than four have factorized expectations. Conjugating a sum of single-register product-state penalty projections gives a local commuting-projector Hamiltonian with unique ground state and gap one. This is a circuit construction of a Hamiltonian for the state. No assumption on a canonical PEPS parent is needed.

## 3. Unpinned cuts

Group registers into independent factors indexed by columns $x$. Factor $x$ uses all vertical registers in $x$, the right registers there and the left registers in $x+1$. The preparation never couples different factors. On a periodic vertical circle label the vertical pairs by $h_y$, with $h_0=h_L$. A factor has the form

$$
 \sum_{\mathbf b} |\xi_{\mathbf b}\rangle_x |\mathbf b\rangle_{x+1,l},
\qquad
 |\xi_{\mathbf b}\rangle =
 2^{-L}\sum_{\mathbf h}
 \prod_{y=1}^L \sqrt{M_{b_y}(h_{y-1},h_y)}
 \,|\mathbf h\text{ copied on vertical edges}\rangle\,|\mathbf b\rangle_b .
$$

The $\xi$ vectors are orthogonal. Their squared norms give the diagonal entries of $P_L$,

$$
 p(\mathbf b)=4^{-L}\operatorname{tr}(M_{b_1}\cdots M_{b_L}).
$$

Indeed the out-registers record the word and the doubled vertical labels record each path. Summing over words gives $4^{-L}\operatorname{tr}(J^L)=1$.

On an infinite cylinder only one factor crosses a transverse cut. Both half maps are well defined by adjoining the fixed unit vectors of all complete factors on the respective sides, equivalently by using the product representation relative to those factors. The cut maps have Gram matrices $P_L$ and $I$. There is no end condition. A wholly finite version uses a $2L$ by $L$ torus and two strips of width $L$. The boundary is the union of two smooth parallel circles, distance $L$ apart. Ordering the circles by which side emits first gives

$$
 G_A=P_L\otimes I,\qquad G_B=I\otimes P_L,\qquad
 G_A^{1/2}G_B^T G_A^{1/2}=P_L\otimes P_L .
$$

These identities also follow by cutting the horizontal pairs in the original contraction. The receiving tensor does not depend on the incoming label except for its physical copy. Even on finite cylinders contracting external legs against the all-zero basis state changes only complete end factors and scalar normalizations, since $M_0$ is constant. No field or phase selection is used in either periodic construction.

## 4. The spectral obstruction

For odd $L$ the all-one word has weight $2\,(1/256)^L$. The swap block has zero trace at odd powers and the other block supplies exactly two positive paths. For even $L$ the all-one weight is also positive. Every other word has weight at least $(1/64)^L$. To see this, reserve a single non-one symbol as the closing step. Walk on hidden states 0 and 1, swapping at each one and using an allowed transition at every other symbol. The reserved step can always close the walk. Every factor along it is at least $1/16$. This proves full support at all lengths.

For odd $L$ the smallest eigenvalue is simple and the ratio of second smallest to smallest is at least $4^L/2$. For the tensor square the ratio is unchanged. The corresponding largest-energy gap of $-\log\rho$ therefore diverges linearly.

For completeness let $H=cI+\sum_X\Phi_X$ act on the full tensor product, with $B_i=\sum_{X\ni i}\|\Phi_X\|$. For a normalized top eigenvector $\psi$ take the cyclic shift $U_i$ in an eigenbasis of its one-site marginal at any site of dimension at least two. Its expectation is zero. The orthogonal vector $U_i\psi$ loses at most $2B_i$ in expectation, as only terms meeting that site change. By the variational principle the difference between the largest two eigenvalues, counting multiplicity, is at most $2B_i$. This also works at the bottom by negation.

Consequently even after arbitrary global change of eigenbasis or a scalar shift, the operator norm distance from the entanglement Hamiltonian to a Hamiltonian with $B_i\le B$ is at least
$(L\log 4-\log 2)/2-B$ by the eigenvalue perturbation bound. The same lower bound on $\epsilon$ holds for an approximation by a Gibbs density between $e^{-\epsilon}\rho$ and $e^\epsilon\rho$ in operator order, by monotonicity of ordered eigenvalues. A fixed blocking does not help. A virtual change of gauge preserving the physical state and the cut dimension preserves this density spectrum. The argument places no constraint on approximation in trace norm.

## 5. Why a stronger injectivity requirement changes this test

Suppose at one cut port $i$ each side admits a bounded patch with uniformly injective tensor map on **all** its exposed virtual legs, including $i$. Other cut legs of the patch may also be exposed. Replacing the patch by the identity metric on its input gives

$$
 m_S I_i\otimes Q_S \ \le G_S \le\ M_S I_i\otimes Q_S
 \quad(S=A,B),
$$

where $m_S,M_S$ bound the squared singular values and $Q_S$ is positive semidefinite on the remaining ports. Indeed the network first appends the exterior and its joining legs, leaving port $i$ untouched, then applies the patch map. Sandwich the patch metric between scalar identities before contracting. Assume full cut support.

For every ordered eigenvalue the same sandwich applies to the density before normalization, with factors $m_A m_B,M_A M_B$ and comparison operator
$I_i\otimes Q_A^{1/2} Q_B^T Q_A^{1/2}$. First compare the middle factor by order, then exchange $Y^\dagger Y$ and $YY^\dagger$ to compare the other factor by order. The transpose preserves positivity. The two lowest comparison eigenvalues coincide, so the density ratio in Section 4 is bounded above by $M_A M_B/(m_A m_B)$. Thus this particular spectral obstruction is impossible under uniform patch injectivity at even one port on both sides. This observation does not prove locality for injective tensors.

The fixed tensor above annihilates, for instance, inputs with $b=1,d=u=0$. Its full cut rank and its product-circuit origin rule out an explanation by discarding a topological sector. The distinction between local injectivity and global cut support is essential here.
