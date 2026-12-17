# Uniform Local-TQO from local constraints on the motion of toric-code defects

Denis Titov · Independent researcher · PC-7062

We give sufficient conditions on bounded patches for a class of two-dimensional interactions. They permit mobile electric and magnetic defects in local ground spaces. We then construct noncommuting examples with a sharp decay exponent. In the examples a positive transverse coupling of any strength gives uniform Local-TQO, whereas removing it destroys uniformity without changing the periodic ground space or closing the gap.

## 1. Local hypotheses

Use square tori with graph distance. At site $x$ put the two qubits on the outgoing positive horizontal and vertical edges. Write $A_x$ for the star of Pauli $X$ operators at vertex $x$, and $B_x$ for the boundary product of Pauli $Z$ operators on the plaquette with lower left corner $x$. Define two arrays of commuting charge projections

$$
Q^e_x=(I-A_x)/2,\qquad Q^m_x=(I-B_x)/2.
$$

All terms of the interaction are fixed positive finite-range translates. They annihilate states without charges in their local check neighborhood. More precisely, for each term one specifies a finite list of nearby checks such that the term kills their joint zero-charge subspace. For each species separately write $Q_x$ for its projection. At every directed nearest-neighbor bond $y=x+e_i$ of its check lattice require a local positive term $h_{xy}$, supported on sites at graph distance at most three from $x$, with the following properties. One can allow a larger fixed radius by increasing the constant margins below.

1. The term commutes with all $Q_z$ of this species for $z\notin\{x,y\}$.
2. With $R_{xy}$ the projector onto its kernel, $Q_xQ_yR_{xy}=0$. On that kernel the two occupation probabilities are comparable. In operator order, for constants $0<a_i\le b_i<\infty$,
   $a_i R_{xy}Q_xR_{xy}\le R_{xy}Q_yR_{xy}\le b_i R_{xy}Q_xR_{xy}$.
3. In the positive horizontal direction $b_1\le\lambda^2$ for a common $0<\lambda<1$.

Each requirement is a finite matrix test. For commutation, only checks overlapping the term need to be inspected. The two species need not have the same $a_i,b_i$. In particular the hypotheses make no assertion that defects are absent in the middle of a patch. The check lattice is connected in both directions by the required terms.

**Theorem.** These conditions give a frustration-free periodic ground space equal to the four-dimensional toric code, a size-independent gap and global topological order. For concentric graph balls $A,B$ of integer radii $r,r+\ell$ with $r\le L/8$ and $r+\ell\le L/2$, define $P_B$ from just the interaction terms supported in $B$. For every operator supported in $A$,

$$
\left\|P_BO_AP_B-\frac{\operatorname{Tr}(P_BO_A)}{\operatorname{Tr}P_B}P_B\right\|
\ \le\ \|O_A\|\min\{2,\,8\lambda^{2(\ell-6)}\}.
\tag{1}
$$

Here and below we use tori large enough for the local interaction patches to embed. Fixed larger patch sizes can be handled by enlarging the trivial range of (1). Rounding real radii costs at most one additional layer.

## 2. Periodic system and local code property

For a horizontal term write $R=R_{xy}$. For any vector $\xi$,

$$
\|Q_y\xi\|\le \lambda\|Q_x\xi\|+(1+\lambda)\|(1-R)\xi\|.
$$

This follows by separating $R\xi$ from $(1-R)\xi$ and applying the kernel inequality. Choose $\epsilon>0$ with $\eta=(1+\epsilon)\lambda^2<1$. Squaring gives $Q_y\le \eta Q_x+C(1-R)$ with $C=(1+1/\epsilon)(1+\lambda)^2$. Since the local nonzero eigenvalues have a fixed positive minimum $\Delta_0$ over the finite list of horizontal terms, summation over each periodic row gives a lower bound by a fixed positive constant times $\sum_xQ_x$. Summing both species, or averaging the two bounds if terms are reused, yields

$$
H_L\ \ge\ c_0\sum_x(Q_x^e+Q_x^m),\qquad c_0>0.
$$

The opposite kernel inclusion is the local annihilation assumption. The checks commute, so the right hand side has no spectrum strictly between zero and $c_0$. The code has dimension four since there are $2L^2$ qubits and one product relation for each of the star and plaquette families. These are the only relations by connectedness of the primal and dual graphs.

We use the following elementary local property of this reference code. Let $W$ consist of all check labels of each species within distance $r+3$ of the center and $P_0$ impose just their simultaneous absence of charges. Then, when this padded patch embeds with a spare layer,

$$
P_0 O_A P_0=c_*(O_A)P_0,\qquad |c_*(O_A)|\le\|O_A\|.
\tag{2}
$$

To see this, expand in Pauli strings. A string anticommuting with some check is killed by compression since all incident check labels are in $W$. Otherwise its $Z$ edges form a primal cycle modulo two and its $X$ edges a dual cycle. Both lift to cycles in a planar diamond. The outgoing edges have endpoints within radius $r+1$, and the centers of the faces adjacent to those edges are also within radius $r+1$ in the planar one-norm. Decompose each cycle into simple loops. Each bounded interior lies inside the convex diamond containing its loop. Filling primal loops with plaquettes and dual loops with stars uses labels within $r+3$, accounting for the offset of face centers. Thus the string acts by a scalar on $P_0$. This proves (2), including for non-Hermitian $O_A$. The same argument on the full code proves global topological order on small balls, for example with diameter at most $L/4$ for large tori. The argument applies also when local interaction terms are noncommuting.

## 3. A bound uniform in the size of the measured region

Small buffers have the trivial bound $2\|O_A\|$. Suppose $\ell\ge6$ and put $D$ equal to the diamond of check labels of radius $r+\ell-3$. It is connected and lifts without wrapping. Every required bond between labels in $D$ is supported in $B$. Fix a unit vector $\xi$ in the range of $P_B$.

**At most one charge of each species in $D$.** Fix a label $z$ and consider $Q_z\xi$. This vector is killed by all the required terms on paths in $D$ avoiding $z$, for that species, by the commutation assumption. At neighbors $x$ of $z$ in $D$, $Q_xQ_z\xi=0$ by the bond exclusion. For any other label, follow a simple path from $z$ to it. On the portion after the first step the two-sided comparison applied to $Q_z\xi$ propagates zero occupation in either direction. Thus $Q_xQ_z\xi=0$ for all distinct $x,z$ in $D$. Since the charges commute, their joint distribution in $\xi$ is supported on configurations with at most one charge of this species. In particular $\sum_{x\in D}\|Q_x\xi\|^2\le1$.

**Moving the whole set.** Put $j=\ell-6$. For each $x\in W$, all steps from $x-je_1$ to $x$ stay in $D$. Therefore for either species,

$$
\sum_{x\in W}\|Q_x\xi\|^2
\le\lambda^{2j}\sum_{x\in W}\|Q_{x-je_1}\xi\|^2
\le\lambda^{2j}.
$$

The shift is injective. In particular $\|(I-P_0)\xi\|^2\le2\lambda^{2j}$. Counting each site with its own worst-case boundary state would lose uniformity in $r$.

**Eliminating cross terms.** For each species the parity $\prod_{x\in W}(1-2Q_x)$ commutes with every $O_A$, since both incident stars and both incident plaquettes of every edge in $A$ occur in these products. Within vectors from $P_B$, the component with both parities positive on $W$ is exactly $P_0\xi$ by the exclusion just proved. For any two vectors from $P_B$ the cross matrix elements between their zero-charge and complementary components thus vanish. This does not require $P_B$ to commute with $P_0$.

Using (2), the compression of $O_A-c_* I$ to $P_B$ is consequently

$$
P_B(I-P_0)(O_A-c_* I)(I-P_0)P_B .
$$

Its norm is at most $4\lambda^{2j}\|O_A\|$. The absolute difference between $c_*$ and the normalized-trace scalar is bounded by this same norm. This proves (1).

## 4. A noncommuting family with a sharp switch

Use a horizontal weight $t=\lambda\in(0,1)$ and vertical weight $t=1$. On a bond for electric charges let $U$ be Pauli $Z$ on the connecting edge. For magnetic charges take Pauli $X$ on the edge shared by the two faces. Each is a self-adjoint unitary flipping exactly the two corresponding check bits and commuting with all other checks. Write $P_{ab}$ for the two endpoint charge sectors. Set

$$
D_{xy}=P_{01}-t U P_{10},\qquad
h_{xy}(t)=P_{11}+\frac{D_{xy}^\dagger D_{xy}}{1+t^2}.
\tag{3}
$$

Use the sum for both species, with horizontal coefficient one and vertical coefficient $\delta\ge0$. Each term is positive, with support within the indicated three layers. Since $D_{xy}D_{xy}^\dagger=(1+t^2)P_{01}$, (3) is a projector. Its kernel is characterized by

$$
P_{11}\xi=0,\qquad P_{01}\xi=t U P_{10}\xi .
$$

Thus $p_y=t^2 p_x$ on the kernel, where $p_x=\|Q_x\xi\|^2$. All local hypotheses hold for $\delta>0$. The terms genuinely fail to commute. For example take electric syndromes on three successive horizontal vertices, with one defect and a second fixed remote defect, in the magnetic vacuum. Choose basis vectors by extending a $Z$ string along the row. On the three possible positions the two bond terms are rank-one projectors along $(-\lambda,1,0)$ and $(0,-\lambda,1)$. The lines are neither orthogonal nor equal.

Independently of $\delta$, the horizontal term obeys

$$
h_{xy}(\lambda)\ \ge\
\frac{1-\lambda}{1+\lambda^2}(Q_y-\lambda Q_x).
\tag{4}
$$

On sectors $10,01$, identify the spaces with $U$ and multiply the difference by $1+\lambda^2$. Its form is $\lambda\|\xi_{10}-U\xi_{01}\|^2$. On $11$ use $(1-\lambda)^2\le1+\lambda^2$, and on $00$ both sides vanish. Summing gives a gap at least $(1-\lambda)^2/(1+\lambda^2)$ and the identical periodic code for **all** $\delta\ge0$.

### Lower bound with transverse bonds present

Take tori as large as necessary, say $L\ge 8(r+\ell+5)$, and let $\Lambda$ be the diamond of radius $M=r+\ell+3$. Every term supported in $B$ has both endpoint labels in $\Lambda$. Indeed it has a nonzero commutator with each of its two endpoint checks by the hopping part in (3), so each must intersect its support. The check supports lie within two layers of their labels. This also avoids any convention about counting cut bonds.

Start with a toric-code state. Create one electric charge at an anchor outside $\Lambda$, and one at a variable $x\in\Lambda$, by a Pauli $Z$ string from the anchor. Choose all strings with a common approach to $\Lambda$ and continue inside the diamond. Denote the resulting unit states by $|x\rangle$. They are orthogonal by their check labels. For neighboring $x,y$ in $\Lambda$ the corresponding electric $U$ maps $|x\rangle$ exactly to $|y\rangle$, since the path difference is a contractible loop of $Z$ operators, a product of plaquette stabilizers. Magnetic checks stay empty. Thus the normalized vector proportional to

$$
\sum_{x\in\Lambda}\lambda^{x_1}|x\rangle
$$

lies in $P_B$ for every $\delta$. Coordinates are lifted about the center. This vector satisfies the horizontal kernel equation in each row and the vertical equation by equality of amplitudes. The exterior endpoint ensures even total electric charge.

For $r=1$, $Q^e_0$ is supported in $A$. Its expectation in this vector is

$$
\frac{1}{\sum_{x\in\Lambda}\lambda^{2x_1}}
\ \ge\ \frac{\lambda^{2M}}{\sum_{i\ge0}(2i+1)\lambda^{2i}}
=\frac{(1-\lambda^2)^2}{1+\lambda^2}\lambda^{2(\ell+4)} .
$$

This uses at most $2i+1$ points in the column $x_1=-M+i$. In the code vacuum its expectation is zero. The norm of the difference from any fixed scalar on $P_B$ is at least half the separation of these expectations. Consequently the exponential rate $\lambda^{2\ell}$ in (1) cannot be improved for this family, even at fixed inner radius.

### Failure without transverse bonds

Take $\delta=0$. In **each** row $|s|\le r-1$ put one electric charge with a distinct fixed exterior anchor in that row. Allow its horizontal position $q$ to range from $-m_s$ to $m_s$ with $m_s=M-|s|$. Use horizontal strings from the anchors and amplitudes proportional to $\prod_s\lambda^{q_s}$ over all such choices. Different choices are orthogonal by charge labels. Every included horizontal term sees either zero occupancy or the kernel ratio in (3), with all other rows held fixed. No pair in an included bond is occupied. Magnetic terms still vanish. This again gives an exact local ground state.

Measure the projection detecting any electric charge at distance at most $r-1$. It is supported in $A$ and vanishes on the vacuum. In the constructed state the position probabilities factor by row. In each occupied row the leftmost allowed point of the inner diamond, $q=-(r-1-|s|)$, has probability at least $(1-\lambda^2)\lambda^{2(\ell+4)}$, by the geometric series. Thus the expectation of the projection is at least

$$
1-\left[1-(1-\lambda^2)\lambda^{2(\ell+4)}\right]^{2r-1}.
$$

For every fixed buffer this tends to one as $r\to\infty$ along the allowed tori. No common function tending to zero can therefore work. This proves the sharp distinction between $\delta=0$ and $\delta>0$ for the exact local kernels. It does not assert a uniform estimate for low but positive energy, or a characterization of all interactions with Local-TQO.
