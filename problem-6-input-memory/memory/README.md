# A three-qubit memory bound for T-face distillation

Research supplement to [Physics Commons issue 270](https://github.com/OpenRSI-Foundation/physics-commons/issues/270), OpenPhysics-Bench Problem 6. Prepared on 6 December 2026. This computer-assisted argument has not been independently reviewed. It gives a restriction on protocols. The numerical threshold is unchanged.

[Two-stream merger and graph proof](merger.md) · [Reproduction script](reproduce.sh) · [Verification output](verified.log)

## Statement

Let $a=\sqrt7$, $t=1/a$ and $r_*=\sqrt3\,t$. Let $K_1$ be the convex hull of the six Pauli eigenstates and the eight Bloch vectors $(\pm t,\pm t,\pm t)$. Consider a finite stabilizer protocol with these restrictions.

1. Each of two independent streams receives fresh independent inputs from $K_1$, one per step. A stream can keep at most three qubits **between** steps. The old register and a fresh input may undergo an arbitrary postselected stabilizer operation with free stabilizer ancillas. Either stream can be empty.
2. At the end one arbitrary stabilizer operation maps the two registers to a single qubit. Classical randomization, feedforward and conditioning on outcomes are allowed. Conditional on a fixed classical history, the streams have no shared quantum memory or initial entanglement.

**For every retained branch of positive probability the output lies in $K_1$.** In particular, its largest signed face coordinate $(|x|+|y|+|z|)/\sqrt3$ is at most $r_*$. At $r=r_*$ a benchmark protocol starting below $r_*$ must strictly improve this coordinate. These protocols cannot do that, even with arbitrarily many inputs. The conclusion also holds for mixtures of fixed branches, since conditional normalization only reweights them.

**Graph consequence.** A pure stabilizer Choi graph whose vertices (including the single output) can be linearly ordered so that every prefix cut has binary adjacency rank at most three is excluded. Thus a code improving the threshold must have linear rank-width at least four. This is a necessary condition. The restriction leaves protocols with larger cut ranks open.

## Reduction rules

For $m=2,3$ write $B_m$ for the hull of all $m$-qubit Clifford images of products of $m$ generators of $K_1$. Put $K_2=B_2$. The essential change in dimension three is that $B_3$ is too small. We enlarge it by the Clifford images of **five** explicit states, obtaining $K_3$. There is no assumption that these are all extreme points.

A pure branch of a stabilizer operation has a stabilizer Choi vector. Refine discarded ancillas by Pauli measurements, and fix the classical history. If the map takes $m$ qubits to $k$, its Choi vector has Schmidt rank $2^d$ across the cut, with $d\le\min(m,k)$. The signed stabilizers supported entirely on the input have dimension $m-d$ over the binary field. This follows by tracing out the outputs in the stabilizer projector, which retains exactly these input terms. Transposition on the input only changes some signs. Diagonalize the input-only and output-only groups by Cliffords. On the remaining $d+d$ qubits the stabilizer is the graph of a symplectic isomorphism, since it has trivial kernel on either side and preserves commutation. A Clifford on one side and sign changes bring it to $d$ Bell pairs. Thus the branch is, up to scale, commuting Pauli projections, decoding, Clifford operations and adding stabilizer poles. See [Fattal et al.](https://arxiv.org/abs/quant-ph/0406168) for the stabilizer bipartition formalism.

One can choose any independent input-only check first. On product inputs, if it anticommutes with a sharp pole, its projection merely implements a Clifford isometry after normalization. In fact if $S$ fixes the input and $P$ anticommutes with $S$, the Clifford $(I+sPS)/\sqrt2$ acts as $(I+sP)/\sqrt2$ on that subspace. On decoding the new sharp check this consumes one fixed pole. If a pole commutes with its local letter, substitute its eigenvalue. If fewer than four factors are corners at the start of a four-to-three step, remove one free pole first. The remaining at most three factors form a state in the three-qubit hull after padding. Further input checks are covered by the three-to-two and two-to-one rules below. If a joint check on an exceptional register and a new pole anticommutes with the pole the same isometry argument leaves the old register up to Clifford. If it commutes, it acts on the old register alone or is scalar.

A two-corner projection to one, after cycling the axes and choosing the syndrome, is either a one-site measurement or a signed $ZZ$ check. In the latter case the absolute coordinates, up to permutation, are $(\sqrt7/4,1/4,0)$ and $(1/3,0,0)$. Both are in the stabilizer octahedron since $(\sqrt7+1)/4<1$ and $1/3<1$. The first pair of values follows from $2t/(1+t^2)$ and $2t^2/(1+t^2)$, while the second follows from $2t^2/(1-t^2)$. A one-site check leaves the other input. This proves the $K_2$ to $K_1$ rule. A pole can be appended to a $K_1$ or $K_2$ state inside $B_2$ or $B_3$ respectively.

## Three-qubit register

Label Hermitian Paulis by $q=x+8z$ for three-bit masks, using $P_q=i^{|x\land z|}X^xZ^z$. Define $f(p,q)$ modulo four by $P_pP_q=i^{f(p,q)}P_{p\oplus q}$. Use an unnormalized Pauli vector $u$, where the actual expectations are $u_q/u_0$. The fresh corner can be taken to have three positive coordinates by a Clifford. The order-three Clifford cycling the axes fixes it and allows its measured letter to be $Z$. For check $P_p\otimes Z$ and outcome $s=\pm1$, take logical $P_q\otimes X^{f(p,q)\bmod2}$. These operators obey the original multiplication table and commute with the check. With $j=f(p,q)$, summing the two projector terms gives
$$
u'_q=
\begin{cases}
a u_q+s(1-j)u_{p\oplus q} & j=0,2,\\
u_q+s(j-2)u_{p\oplus q} & j=1,3 .
\end{cases}
$$
The trace coordinate is $a u_0+s u_p$. This formula, including the anticommuting sign from $ZX=iY$, is implemented in [algebra3.py](algebra3.py).

Start at $u_q=a^{3-|x\lor z|}$ and denote a path by successive pairs $(p,s)$. The five additional states are

- $A=(56,+)$ and $B=(56,-)$,
- $C=A(7,+)$ and $D=A(25,+)$,
- $E=C(25,+)$.

Here $56$ is $ZZZ$. A register of three independent corners and one fresh corner can be reduced by any single nonidentity check. For a check involving the fresh corner, local cycles and permutations reduce the old part to weight zero, one, two or three. Weight zero simply removes the fresh state. Weights one and two are covered for both signs by [base.json](base.json), using $p=8,24$. Weight three gives $A,B$. A check on the old register alone is handled by the three-to-two rule below, followed by adding the fresh state. Either a preexisting three-qubit Clifford or a change of logical basis can be absorbed in the check and final Clifford.

For each of $A,\ldots,E$ we verify **all** $63\times2$ nonidentity choices on the old register paired with the fresh $Z$. The counts sent to another listed state by the certificates are $13,0,12,3,0$, respectively. The other cases admit exact convex covers in $B_3$. Grouping the 630 outputs uses 168 representatives, 165 with convex covers and three directly in the list. The checker verifies a signed symplectic Pauli map for every grouping by the generator multiplication identities and equality of all normalized coordinates. Matching a sorted histogram is never sufficient.

For a measurement on the three old qubits alone, [reduce3.py](reduce3.py) forms two independent anticommuting pairs in the commutant modulo the measured label and lifts their products with the correct phases. The checker verifies the full multiplication table. With $q$ a commuting representative, the projected coordinate is proportional to
$u_q+s(1-f(p,q))u_{p\oplus q}$, with the logical frame sign included. Each of the five states and the triple corner have all 126 outcomes covered inside $K_2$. These are the 756 certificates in [pairs.json](pairs.json).

These tests prove closure of the register. For a convex mixture, postselection reweights each component by its probability of producing the selected outcome. Zero-probability components disappear, so closure on the generating states suffices. For a step on four inputs keeping at most three qubits there is at least one input check. Project it first by the rules above, then reduce further if necessary. With fewer old qubits one can pad the register by free poles. This proves the one-stream induction independently of any earlier enumeration through eleven inputs.

## Exact convex arithmetic

[basis.cpp](basis.cpp) generates all decompositions of the six-dimensional binary symplectic space as an orthogonal sum of three nonsingular planes. An anticommuting pair spans a plane. Ordering its three nonzero labels removes redundant bases. There are 336 planes and 1,120 unordered decompositions. Choosing a signed local pole or any corner on each plane is sufficient since any single-plane orientation or sign convention permutes these choices. Multiplying commuting Pauli representatives accounts for the cross signs. The sorted set has 665,240 columns, of which 1,080, 10,080, 80,640 and 573,440 have zero, one, two and three corner factors respectively. Two-qubit columns are generated independently by the same construction on two planes.

For a token of magnitude $1,2,3,4$ the corresponding entry multiplied by $7a$ is respectively $7a,7,a,1$, with the token sign. Token zero means zero. The verifier also allows the 126 single-Pauli axes, each a uniform mixture of stabilizers. For scaled columns $V_i$, denominators $d>0$ and numerators $w_i\ge0$, all over $\mathbb Z[\sqrt7]$, it checks
$$
d u_j=\sum_i w_i V_{ij}\quad (j\ne0),\qquad d u_0\ge 7a\sum_i w_i .
$$
The slack multiplies the maximally mixed state. Comparisons of opposite-sign terms reduce to comparing integer squares. The verifier does not use floating point. The optional [separating functionals](separators.json) show that all five listed additions lie outside $B_3$. In [separate.py](separate.py) a tentative maximizing column is chosen numerically, then its dominance over every column is checked by integer inequalities. The separation calculation is independent of the closure argument.
