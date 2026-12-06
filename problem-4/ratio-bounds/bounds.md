# Problem 4. A weight-dependent obstruction for a primitive translation, and a cube obstruction

Denis Titov (DTitovAI), 6 December 2026. AI-assisted research note extending [issue 267](https://github.com/OpenRSI-Foundation/physics-commons/issues/267). These are necessary conditions. No new encoding or L4 claim is made. The arguments use only physical Pauli commutations and weights, before imposing any stabilizer constraints.

## 1. One side of length one

**Theorem.** Suppose an encoding of the infinite simple cubic lattice has a rectangular translation cell with one side of length one, $M$ modes and $Q$ qubits. If all edges and their two-endpoint parity dressings have physical weight at most four, then
$$
 Q\ \ge\ M+1+\left\lceil\frac{M-1}{2}\right\rceil
 \ =\ \left\lfloor\frac{3M}{2}\right\rfloor+1 .
$$
We also retain the independent bound $Q\ge M+2$. There is no restriction on which cells the words meet, apart from finite support. Vertex words need not be single-qubit operators.

**Folded dimension.** Work modulo Pauli phases over the Laurent ring
$R=\mathbb F_2[x^{\pm1},y^{\pm1},z^{\pm1}]$, indexing translates of the entire cell. Write $J$ for the ordinary binary Pauli symplectic matrix, $[p,q]=\bar p^T J q$ with the bar inverting monomials, and $p(1)$ for evaluation at $(1,1,1)$. Thus $p(1)$ sums the binary Pauli labels at all translates of each qubit type. The coefficients of the pairing give the commutations at every displacement. In particular the pairing at one is alternating.

Choose one mode as root. Write $V_i$ for the vertex words, $D_a$ for an edge path from the root to its translate by one cell in direction $a$, and $U$ for the binary span of the folds of finite closed edge chains. A path pairs with a path by the parity of common boundary vertices, and with a vertex by incidence at its boundary. This follows for individual edges from the prescribed relations, including the zero pairing of an edge with itself, and then by bilinearity. Closed chains consequently pair identically to zero with every path and vertex. For $x_a=x,y,z$ as appropriate,
$$
 [D_a,D_b]=(1+\bar x_a)(1+x_b),\qquad
 [V_i,D_a]=0\quad(i\ne\mathrm{root}),\qquad [V_i,V_j]=0 .
$$

The folds of the $M-1$ nonroot vertices and three paths are independent modulo $U$. In a putative relation, pairing with the fold of a path from the root to each nonroot vertex first eliminates all vertex coefficients. If some $D_a$ still occurs, let $p$ be the indicated sum of original paths and closed chains, so $p(1)=0$. Specialize $x_a=1+t$ and the other two variables to one, modulo $t^3$. Then $\bar t=t+t^2$. Writing $p=t u+t^2 v$ gives $[p,p]=t^2 u^TJu=0$, whereas the boundary formula gives $t^2$. This proves independence. The combined space is isotropic at one, hence
$$
 M+2+\dim U\le Q. \tag{1}
$$

**Parallel edges.** Let $z$ be the direction of side one. For every mode $i$ take the forward edge $E_i$ in this direction and the two strings
$$
 p_{i,0}=E_i,\qquad p_{i,1}=E_i+(1+z)V_i.
$$
Addition denotes Pauli multiplication modulo phase. The incidence relations give
$$
 [p_{i,a},p_{j,b}]=\delta_{ij}\delta_{ab}\,(z+z^{-1}). \tag{2}
$$
Indeed the undressed diagonal is $s=z+z^{-1}$, the mixed term from the endpoint vertices is $(1+\bar z)(1+z)=s$, and all vertex-vertex terms vanish. Both words fold to the same vector $c_i$. Connecting the root to $i$, taking this forward edge and returning by the translated connecting path shows $c_i\in D_z(1)+U$. No $c_i$ is zero. Put $C=\operatorname{span}\{c_i\}$, $r=\dim C$. Independence above gives
$$
 r\le1+\dim U\le Q-M-1,\qquad
 \dim\big(C+\operatorname{span}\{V_i(1):i\ne\mathrm{root}\}\big)=r+M-1. \tag{3}
$$
The latter space is isotropic.

**Support lemma.** A qubit type is one coordinate pair of the Laurent vector, at any translation. For a nonzero fold $c$ occurring among these strings let $h$ count its nonidentity types.

* A nonzero self-pairing requires distinct Pauli axes on at least one type at different positions. Hence $h\le3$. For $h=2,3$ every string with this fold uses only its folded types. An additional type with zero fold would need at least two letters. The only way to fit is $h=2$ with two singles and a cancelling identical pair, whose self-pairing vanishes.
* For $h=1$, each string must use at least two letters on the unique folded type. Otherwise the other at most three letters must have zero fold and account for $s$. The only possibility with nonzero self-pairing is $X,Y,Z$ on one other type at three distinct translations. Each unordered pair contributes the two opposite monomials of its displacement. To give just $z+z^{-1}$, two of the three displacements must agree up to sign. The three points are then in arithmetic progression. The remaining displacement is twice an integer vector, which cannot be a primitive cell step.
* Thus a string with $h=1$ can use at most one additional type, carrying two identical letters. Its restriction to the central folded type already has self-pairing $s$. Across **all** strings with this same fold, there are at most two distinct additional types. Choose one string using each distinct additional type. By (2) their central restrictions are mutually orthogonal with nonzero self-pairings, because their other types are disjoint. They are independent in the two-dimensional space over the fraction field of $R$.

**Counting all types at once.** Distinct one-type folds lie on different types. Two different nonzero axes on the same type would violate isotropy. Hence the one-type folds are independent. Extend all of them to a basis of $C$ chosen from the occurring folds. If there are $b$ one-type basis members, the union of the supports of all folds uses at most $b+3(r-b)$ types, since it equals the union for a basis. The support lemma adds at most $2b$ types to cover every actual $p_{i,a}$. In total at most $3r$ types are used.

Every $V_i$ is supported on this same union, since $(1+z)V_i=p_{i,0}+p_{i,1}$ and $R$ has no zero divisors. On $k$ qubit types an isotropic binary space has dimension at most $k$. Applying this to (3) yields
$$
 M-1+r\le3r,\qquad Q\ge M+1+r\ge M+1+\lceil(M-1)/2\rceil .
$$
This proves the theorem. In particular the ratio target requires **every** side to be at least two, so at least eight modes. This proof uses neither a finite cutoff on translations nor a numerical search.

## 2. The eight-mode cube with support restricted to endpoint cells

**Proposition.** Suppose the cell is $2\times2\times2$, vertices and within-cell edges live in their own cell, and crossing edges live in the union of their endpoint cells. At weight at most four one needs $Q\ge13$. The restriction on support is essential to this argument.

**Face ranks.** In the central cell keep eight vertices, seven internal edges on a spanning tree and the 24 restrictions $H_{u,f}$ of crossing edges to that cell, one for each corner $u$ on each face $f$. For each of the six faces define a binary symmetric matrix $B_f$ of order four. Set its diagonal to one and its off-diagonal entries to the pairings of the corresponding restrictions. Opposite faces have identical matrices in matching tangential order. Indeed two distinct parallel bonds between the same two cells have no common endpoints. Their two cell contributions to the pairing cancel, and translation gives the claim.

The 39-word commutation matrix is the restriction of
$$
 G=I_{16}\oplus\bigoplus_f B_f
$$
to the even subspace of 40 abstract coordinates. To see this, use two coordinates $\gamma_u,\gamma'_u$ per mode and one $\eta_{u,f}$ per half-edge. Represent the three kinds of words by $\gamma_u+\gamma'_u$, $\gamma_u+\gamma_v$, and $\gamma_u+\eta_{u,f}$ respectively. For distinct faces the physical intersections are confined to the central cell, so this gives all pairings, including the zero diagonal. These abstract vectors are the incidence columns of a tree and form a basis of the even subspace. Restricting a bilinear form to a hyperplane drops rank by at most two. Writing $r_d$ for the common rank in each opposite pair,
$$
 2Q\ge16+2(r_x+r_y+r_z)-2 .
$$
If $Q\le12$, some $r_d=1$. A rank-one symmetric matrix with all diagonal entries one is all ones.

**Two light cliques.** On each face of this opposite pair the eight words $H_{u,f}+bV_u$, $b=0,1$, anticommute pairwise. For each of the four matched bonds let $a_u,b_u$ be the maximum weights of the two respective end choices. Then $a_u+b_u\le4$ since the two choices are independently scored and have disjoint supports. For any anticommuting Pauli family $\sum_P 3^{-\mathrm{wt}(P)}\le1$. In a product state with Bloch vector $(1,1,1)/\sqrt3$ these terms are squared expectations. Their sum is at most one by squaring the linear combination of the Hermitian words with their expectations as coefficients.

Summing over both cliques gives $\sum_u2(3^{-a_u}+3^{-b_u})\le2$. Each pair contributes at least $4/9$, and any pair other than $(2,2)$ contributes at least $20/27$. Since $20/27+3(4/9)>2$, all maxima are two. Even one word of weight one would give $1/3+7/9>1$ on its face. All eight words on either face therefore have weight two.

**Perpendicular bonds.** The eight supports on one such face are pairwise intersecting two-element sets. They form a star or are contained in a triangle. Indeed two distinct pairs meeting at a point force any pair missing that point to join their other two entries. A triangle cannot host eight anticommuting words, whose off-diagonal-ones commutation matrix has rank eight. In the star, fixing the centre letter forces a common leaf and distinct leaf letters. There must be three groups of sizes $3,3,2$, and their leaf sites are distinct since different centre letters require commuting leaf letters. Thus the words span all binary Paulis on four qubits.

For each index $i$, a word anticommuting with just that member has a unique restriction to these four qubits, the sum of all seven other members. The sum of all eight has the centre letter of the size-two group and one letter on that group's leaf. For each of the six indices in the two size-three groups the required restriction therefore has weight three.

Fix a perpendicular axis. At each of the four corners of this face take the outgoing half-edge in that perpendicular axis, with either vertex dressing. Its pairing with the eight words is exactly the corresponding unit vector. This follows from incidence because the two outside cells are different. Thus at least three of the four corners have maximum perpendicular half-edge weight at least three. Across the two parallel crossing bonds in that plane, translation pairs up the four corners by toggling the perpendicular coordinate. At least one pair has both maxima at least three, contradicting the physical weight bound of four. This proves the proposition.

## Scope

Within the allowed rectangular shapes, Section 1 excludes every shape with a side one. Section 2 excludes the smallest remaining cube **only** with the stated support restriction. There is no exclusion here of the general cube or of all larger three-dimensional cells. The official checker tests a supplied encoding, not these necessary conditions.
