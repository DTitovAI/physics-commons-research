# A stronger lower bound for square Hubbard encodings

For the open square of side $L\ge6$, let $C_L$ be the minimum total Pauli weight of the spinful Hubbard Hamiltonian under faithful Majorana-to-Pauli encodings on $2L^2$ qubits, with the term counts in OpenPhysics-Bench Problem 5. Then

$$
\boxed{C_L\ \ge\ 30L^2-40L-12.}
$$

This gives **1588** for $L=8$ and **7028** for $L=16$. The corresponding bounds in submission 194 were 1516 and 6636. The asymptotic lower bound on the mean weight per Hamiltonian term increases from $28/11$ to $30/11$. The theorem covers encodings that mix the two spins. [Previous proof](proof.md) · [Submission 194](https://github.com/OpenRSI-Foundation/physics-commons/issues/194)

## Axis costs

For each physical qubit, write $x,z$ for the two columns of its binary Pauli representation across the Majorana generators. Its three axes are $x,z,x+z$. Let $w(a)$ count Hamiltonian terms containing an odd number of generators in the mask $a$. The total weight of an encoding is $\tfrac12\sum_a w(a)$ over all physical axes.

Flip the two Majorana labels on one sublattice so that hopping joins corresponding layers across grid edges. A mask then has two site subsets $A_s,B_s$ for each spin $s$. Put $D_s=A_s\triangle B_s$ and $h_s=\partial A_s+\partial B_s$, where $\partial$ counts cut edges on the open grid. The full cost and a cost for one spin are

$$
w=h_\uparrow+h_\downarrow+2|D_\uparrow\cup D_\downarrow|,
\qquad w_s=h_s+2|D_s|\ \le w .
$$

These identities count the hopping terms, the two number terms and their on-site product with the multiplicities of the problem. Each spin can have its two layers complemented simultaneously without changing either cost. [Derivation and conventions](proof.md)

## A rank bound for restrictions of Pauli axes

Choose $k\ge4$ pairwise anticommuting Majorana rows. Call an axis *splitting* on these rows if its restriction has at least two ones and at least two zeroes. At least $k-2$ of the physical axes are splitting.

To prove this, identify restrictions that differ by the constant vector. Every nonsplitting restriction is zero or the class of a unit vector. The three restrictions on a physical qubit sum to zero. For $k\ge4$, the sum of distinct unit classes is neither zero nor a unit class. Thus a qubit with no splitting axis has restrictions of rank at most one modulo constants.

Suppose $a$ qubits have exactly one splitting axis and $b$ have at least two. On each of the $a$ qubits the two nonsplitting axes have distinct unit classes. Erase the coordinate supporting one of these two classes, once per such qubit. There are $k'\ge k-a$ coordinates left. On their even-sum coefficient subspace constants vanish. Every qubit of the first two types, with zero or one splitting axis before erasure, contributes zero to the commutation form on this subspace. Its contribution is the alternating form $xz^{\mathsf T}+zx^{\mathsf T}$, and its two column restrictions are now dependent there. Each of the other $b$ qubits contributes rank at most two.

The original row commutation matrix on the surviving coordinates is $I+\mathbf1\mathbf1^{\mathsf T}$ over $\mathbb F_2$. On the even-sum subspace this is the dot product. Its radical has dimension at most one, since the orthogonal complement of the even-sum subspace consists of the constant vectors. Its rank is at least $k'-2$, also valid when $k'\le2$. Hence $2b\ge k'-2\ge k-a-2$, and the number of splitting axes is at least $a+2b\ge k-2$.

## Which cuts split two or more terminals on both sides?

Use zero-based grid coordinates. Retain all strictly interior sites except the four corners of the inner $(L-2)\times(L-2)$ square. Denote this set by $R$. Its size is $k=(L-2)^2-4=L^2-4L$. For each spin take **one physical Majorana of the same original kind** at every site in $R$. In the flipped coordinates the chosen layer alternates with the parity of the site.

**Grid lemma.** For a grid cut of size at most five, the minority side contains at most six sites and at most one site of $R$. If it meets $R$, its cut is at least four.

The numbers of nonconstant rows and columns sum to at most the cut size. Since $L>5$, there is a constant row and a constant column. Their intersection fixes the common value on every constant row or column. All sites of the other value lie at intersections of nonconstant rows and columns, at most $\lfloor25/4\rfloor=6$ sites.

Consider a connected component of this minority, occupying $h$ rows and $d$ columns. It cannot reach opposite sides, since connectedness would require all $L$ rows or all $L$ columns to contain minority sites. In the interior its perimeter is at least $2h+2d$, which is at least six for two or more sites. If it touches only the top side, its perimeter is at least $2h+d$. To meet $R$ it must have $h\ge2$, so a perimeter at most five permits only $h=2,d=1$. The other single-side cases follow by rotation. If it touches two adjacent sides and reaches the interior, $h,d\ge2$ and its perimeter is at least $h+d$. It fits in a $2\times2$, $2\times3$ or $3\times2$ corner rectangle. Each contains at most one retained site because the inner corner was removed. In every case a component meeting $R$ costs at least four edges. Perimeters add over components, so two such components cannot occur.

**One-spin cut bound.** If $w_s\le11$, the chosen terminals for spin $s$ do not split. Write $A,B,D$ for its two layers and their symmetric difference. We have $|D|\le5$ and $\partial D\le\partial A+\partial B$, by counting cut edges individually.

If both layer cuts have size at most five, their small sides each have at most six sites. They have the same orientation up to a simultaneous complement. Opposite orientations would give $|D|\ge L^2-12>5$. Normalize both layers to their small sides. For two selected terminal bits to be one, the layers must meet $R$ at different sites. This would give $\partial A,\partial B\ge4$ and $|D|\ge2$, hence $w_s\ge12$.

Otherwise one layer cut has size at least six, and the other has size at most five. Normalize the latter to its small side. If it meets $R$, it costs at least four. The two layers differ, so $w_s\ge6+4+2$. If the small layer misses $R$, two selected ones must come from the other layer. Their sites belong to $D$, are interior, and have the same checkerboard colour. If $|D|=2$ the two sites are nonadjacent and $\partial D=8$, forcing $w_s\ge12$. If $|D|\ge3$, then $\partial D\le11-2|D|\le5$. The grid lemma applies with $D$ as its small side, since $|D|\le5$. It cannot contain both retained sites. Thus one of the two bit values occurs on at most one terminal in every case.

The threshold twelve is attained for one spin by selecting just two of the chosen Majoranas. Both have weighted degree six and there is no edge between them in the two-layer graph.

## Charge the two spins to the cost above ten

For an axis let $b_s$ be one if it splits on the terminals of spin $s$, and zero otherwise. The one-spin bound gives $w\ge12$ if either spin splits. If both split and the second spin has a nonconstant layer, then $h_\downarrow\ge2$ and $w\ge w_\uparrow+h_\downarrow\ge14$. If both layers of the second spin are constant, splitting requires their constants to differ, and $w\ge2L^2$. Consequently

$$
(w-10)_+\ \ge\ 2(b_\uparrow+b_\downarrow).
$$

The rank bound applies to each spin's $k$ original Majoranas, even when the encoding mixes spins. Summing gives

$$
\sum_a (w(a)-10)_+\ \ge\ 4(k-2).
$$

## The truncated sum

The threshold count in the previous proof gives $\sum_a\min(w(a),10)\ge2(28L^2-32L-20)$. The spaces and their ranks there can be used with a joint count of the exceptional axes to gain another 24 in this sum. [Threshold table and singleton argument](proof.md)

Let $K$ be the span of the two full-spin masks. Write $z$ for the number of physical axes in $K$, and $s$ for the number equal to a single Majorana plus an element of $K$. The two full-spin masks commute, so $z\le2$. The singleton argument bounds the number from each spin by four. A physical full-spin axis anticommutes with every singleton lift in its spin, and a physical axis anticommutes with only two other physical axes. The sum of the two full-spin masks anticommutes with every singleton lift. Thus for $z=0,1,2$ one has, respectively, $s\le8,6,4$. In particular $z+s\le8$.

At thresholds zero through three the old table charges two axes per threshold and the exact count is $z$. At thresholds four through nine it allows eight exceptions per threshold in addition to the containing-space bound. Each actual singleton lift can count as an exception for at most four of these thresholds. An interior lift costs six, while a boundary lift already belongs to both containing spaces at eight and nine. Thus the old allowance of $4\cdot2+6\cdot8=56$ is replaced by at most $4z+4s\le32$. It follows that

$$
\sum_a\min(w(a),10)\ \ge\ 2(28L^2-32L-8).
$$

Adding the excess, dividing by two and substituting $k=L^2-4L$ proves the stated bound.

## Reproduction and comparison

The independent numerical check constructs one spin directly in the original Majorana labels. Each hopping edge has capacity one and each on-site rung has capacity two. A minimum cut separating any two chosen terminals from any other two has capacity twelve. To check this with a quadratic number of flows, fix three anchor terminals. Any putative violating cut leaves at least two anchors on the same side. For each pair of anchors, check every pair of sources among the remaining terminals. Isolating the two sources gives the matching upper bound of twelve. Restoring an excluded inner corner gives a control cut of capacity ten. The script also checks all single-spin mask classes through cost eleven by the earlier exact enumeration, tests the rank lemma on small Pauli families, and verifies the two-spin inequality on every axis of both submitted example encodings. Run from this folder with Python 3.10+, NumPy and SciPy.

~~~sh
python3 verify_spin_cuts.py
~~~

The official checker evaluates explicit encodings. The new lower bound is an analytic result, supported by the separate cut calculation. The optimum is still open at both benchmark sizes. [Verification program](verify_spin_cuts.py) · [Recorded checks](spin_cut_checks.json)

Soga's unrestricted bound counts weight-one Hamiltonian terms. Ivory also studies a spin-separated ternary-tree class, and Hernandez supplies explicit encodings. The previous unrestricted lower bound of submission 194 uses low-weight axis spaces. The present argument uses the ranks of restrictions to selected Majorana rows and terminal cuts for both spins. The literature reviewed on individual Majorana weights, Jordan–Wigner orderings and numerical Hubbard encodings supplies different results. No matching bound was found in these sources. [Soga](https://github.com/OpenRSI-Foundation/physics-commons/issues/135) · [Ivory's scope clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7407628621) · [Hernandez](https://github.com/OpenRSI-Foundation/physics-commons/issues/41) · [Jiang et al.](https://arxiv.org/abs/1910.10746) · [Chiew and Strelchuk](https://arxiv.org/abs/2110.12792) · [Yang et al.](https://arxiv.org/abs/2604.17630v2)
