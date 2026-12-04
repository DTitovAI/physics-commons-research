# A lower bound on the total Pauli weight of the square Hubbard Hamiltonian

Let $C_L$ be the minimum in OpenPhysics-Bench Problem 5 on an open $L\times L$ square. There are $N=L^2$ sites, $n=2N$ qubits and $2n$ Majorana generators. Every nearest-neighbour bond contributes two hopping bilinears per spin. Each site contributes the two number bilinears and their quartic product, each counted once. The cost of a Pauli word is its support size. All faithful Majorana-to-Pauli encodings on these $n$ qubits are allowed.

**Theorem.** For every $L\ge5$,

$$
 C_L\ \ge\ 28L^2-32L-20 .
$$

This gives **1516** at $L=8$ and **6636** at $L=16$. The limiting lower bound on the mean weight per Hamiltonian term is $28/11$, since there are $11L^2-8L$ terms. The argument below is independent of any computation.

## 1. Count three axes per qubit

Work over $\mathbb F_2$ and disregard Pauli phases. Let $M$ list the encoded Majoranas by rows, with two columns per output qubit, and let $J$ be the standard binary Pauli symplectic form. Pairwise Majorana anticommutation gives $MJM^\mathsf{T}=H=I+\mathbf1\mathbf1^\mathsf{T}$. The dimension $2n$ is even, so $H^2=I$, $M$ is invertible, and $M^\mathsf{T}HM=J$.

Consequently the two columns $x_q,z_q$ of each qubit span a nondegenerate plane $P_q$ for the form

$$
 B(a,b)=a\cdot b+(|a|\bmod2)(|b|\bmod2).
$$

These planes are mutually orthogonal and their sum is direct. Call the three nonzero vectors in each plane its axes. For a binary mask $a$ indexed by the Majoranas, let $w(a)$ count Hamiltonian terms having odd intersection with $a$. A term acting on qubit $q$ contributes to exactly two of $w(x_q),w(z_q),w(x_q+z_q)$. An identity contributes zero. Thus the cost of any encoding is half the sum of $w$ over its $3n$ axes.

Let $B_U$ denote the restriction of $B$ to a subspace $U$. At most

$$
 \dim U+\tfrac12\operatorname{rank}(B_U)
$$

physical axes can lie in $U$. Indeed, $P_q\cap U$ has dimension 0, 1 or 2 and contains respectively 0, 1 or 3 axes. The sum of the dimensions is at most $\dim U$. Each whole plane accounts for one extra axis. If $k$ whole planes lie in $U$, their orthogonal direct sum is nondegenerate of dimension $2k$, so the rank is at least $2k$.

## 2. Express mask cost as grid cuts

At site $(r,c)$ relabel each of the two Majoranas of a spin by adding $(r+c)\bmod2$ to its type modulo two. The two hopping bilinears on each bond now join equal layers of a spin. A mask is specified by four site subsets $A_s,B_s$, two layers for each spin $s$. Write $\partial A$ for the number of grid edges with exactly one end in $A$, and put $D_s=A_s\triangle B_s$, $D=D_\uparrow\cup D_\downarrow$. The exact weight identity is

$$
 w=\sum_s(\partial A_s+\partial B_s)+2|D|.
$$

The last term counts both number bilinears and the quartic because their three local parities are $d_\uparrow,d_\downarrow,d_\uparrow+d_\downarrow$. Simultaneously complementing both layers of either spin leaves every term parity invariant. The two full-spin masks generate the kernel $K$ of $w=0$, by connectedness of each grid layer. Each has even size, and $K$ is totally isotropic.

For fixed mismatches $D_s$ the same identity becomes

$$
 w=2|D|+\partial D_\uparrow+\partial D_\downarrow+2h .
$$

Here $h$ is the sum, over spins, of the numbers of disagreeing $A_s$-bits on edges whose endpoints have the same membership in $D_s$. Across a cut edge of $D_s$, exactly one of the two layers changes. Elsewhere both change together.

**Singleton exceptions.** Among all physical axes, at most eight can equal $e_i+k$ for a single Majorana $i$ and $k\in K$. Partition these vectors by the spin of $i$ and by the coefficient of its own full-spin mask in $k$. Within any one of the four groups, two different labels $i\ne j$ have $B(e_i+k,e_j+k')=1$. Indeed, the singleton term is one, the two own-spin coefficients cancel, and $B(k,k')=0$. If a group uses two or more different labels, all its axes must lie on the same qubit because axes of distinct qubits commute. A plane has at most two odd vectors, and every singleton lift is odd. If the group uses just one label, only the other-spin coefficient can vary, which also gives at most two axes. This proves the assertion.

## 3. Locate the masks of small cost

Let $F$ be the outer boundary of the square, $F_2$ its outer two rings, $T$ its four corners, and $V$ the corners together with the two boundary neighbours of each. Their sizes are $b=4L-4$, $b'=8L-16$, 4 and 12 respectively. A *site pair* means the mask containing both Majoranas of one spin at one site. For a set $S$ of sites, let $P(S)$ be the span of its site pairs and $E(S)$ the space of arbitrary Majorana masks supported there. Let $Q(T)$ be the span of the even subsets of the four site Majoranas at each corner separately.

The following table gives a space containing every axis of cost at most $t$, with the singleton exceptions permitted for $t\ge4$. The last column includes those exceptions.

| Threshold $t$ | Containing space $U$ | $\dim U$ | $\operatorname{rank}(B_U)$ | Upper bound on axes of cost $\le t$ |
|---|---|---:|---:|---:|
| 0, 1, 2, 3 | $K$ | 2 | 0 | 2 |
| 4, 5 | $K+P(T)$ | 10 | 0 | 18 |
| 6 | $K+P(F)+Q(T)$ | $2b+6$ | 8 | $2b+18$ |
| 7 | $K+P(F)+E(V)$ | $2b+26$ | 48 | $2b+58$ |
| 8 | $P(\text{all sites})+E(F)$ | $n+2b$ | $4b$ | $n+4b+8$ |
| 9 | $P(\text{all sites})+E(F_2)$ | $n+2b'$ | $4b'$ | $n+4b'+8$ |

**Grid facts.** If a site subset has cut at most three, it differs from the empty or full grid on at most two boundary sites. A cut of size two isolates a corner. To see this, the numbers $r,c$ of mixed rows and mixed columns satisfy $r+c\le\partial A$. Some row and some column are constant, and their intersection fixes the common colour of every constant row or column. The other colour fits in $rc\le2$ cells. A singleton has cut equal to its degree. Two cells have cut equal to the sum of their degrees, reduced by two when adjacent. Two cells with cut at most three must be a corner and its neighbour.

Deleting a single vertex $v$ leaves the grid connected. For example, each surviving row segment of the row through $v$ reaches a complete adjacent row, and the other rows connect around the missing vertex. If $v$ is interior, the remaining graph has no bridge. Every nonperimeter edge has two incident unit squares with disjoint off-edge vertices, so one survives. Every perimeter edge still lies on the perimeter cycle. If $v$ is on the boundary, the only possible bridge isolates a corner adjacent to $v$. Indeed, a surviving perimeter edge loses its own incident square only if $v$ is an off-edge vertex of that square. For a boundary $v$, this happens at a corner square, where the surviving edge attaches the corner. All other edges lie on a surviving square. The original grid has no bridge.

**Thresholds through seven.** A nonconstant cut has size at least two. If $D$ is empty, $w=2(\partial A_\uparrow+\partial A_\downarrow)$. For $w\le7$, at most one spin has a nonconstant layer. The grid facts place its minority site pairs on the boundary, and for $w\le5$ at a single corner. Cost below four gives only $K$.

If $|D|=1$ at $v$ and just one spin mismatches, the base cost before $2h$ is $2+\deg v$. With $h=0$ the result is a singleton lift because the other vertices are connected. At $w\le7$, $h\le1$. The only possible change outside $v$ when $h=1$ crosses a bridge after deleting $v$. This adds a site pair at a corner adjacent to $v$, so the exceptional support lies in $V$. This case costs at least seven since $v$ then has degree three. If both spins mismatch at $v$, the base cost is $2+2\deg v$. Through threshold seven this requires a corner and $h=0$. After a kernel translation the mask is an even subset of that corner.

If $|D|=2$, both spins mismatching somewhere would give cost at least eight. For one spin and $w\le7$, the two sites must have cut at most three, hence they are a corner and its neighbour. Then $w=7$ and $h=0$. The pair and its complement are each connected, so the mask is supported in $V$ up to $K$. Three or more mismatching sites cost at least eight in this range. These cases prove the first four table rows.

**Thresholds eight and nine.** It suffices to locate the mismatches. If all mismatches lie in $S$, the mask belongs to $P(\text{all sites})+E(S)$. For $w\le9$, $|D|\le4$. If $|D|\ge3$, the sum of the two mismatch cuts is at most three, so only one spin can mismatch. Its mismatch set would have three or four sites and cut at most three, which the grid facts exclude for $L\ge5$.

For $|D|=1$ with an interior mismatch, two active spins cost at least ten. With one active spin, $h\le1$. The grid with an interior vertex deleted has no bridge, so no other layer change is possible and this is a singleton lift. For $|D|=2$ containing an interior site, a two-site set containing that site has cut at least five. An interior vertex has no corner neighbour. A two-site set containing a site at distance at least two from the boundary has cut at least six. Thus with just one active spin, the respective minimum costs are nine and ten. With both spins active, the spin containing the specified interior mismatch has cut at least four and the other at least two, giving cost at least ten. This proves the last two table rows.

**Dimensions and ranks.** Paired bits at separate spin-sites commute and are independent. Wherever all boundary pairs are included, a full-spin mask can be replaced by its restriction to the complementary interior, an even mask orthogonal to the indicated boundary coordinates. The even subspace of four Majoranas at a corner has dimension three and rank two for $B$, with the all-four mask generating its radical. It adds one dimension to the two existing corner pairs. The full space on $4s$ Majoranas has rank $4s$, since $I+\mathbf1\mathbf1^\mathsf{T}$ is invertible in even dimension. Site pairs outside that support are mutually orthogonal and in its orthogonal complement. These observations give the dimensions and ranks displayed above.

## 4. Sum the integer thresholds

For each axis, $w\ge\sum_{t=0}^9 \mathbf{1}_{w>t}$. If $m_t$ denotes the last column of the table, counting the $3n$ axes gives

$$
 2C_L\ge\sum_{t=0}^9(3n-m_t)
       =28n-8b-4b'-136.
$$

Substituting $n=2L^2,\ b=4L-4,\ b'=8L-16$ proves the theorem.

## Verification and scope

The accompanying script independently enumerates masks up to cost eleven modulo $K$ and recovers both finite lower bounds. It also tests every one of its masks through threshold nine against the corresponding geometric space. The official program measures the cost of the explicit finite encodings accompanying this proof. The optimum remains open at both sizes.
