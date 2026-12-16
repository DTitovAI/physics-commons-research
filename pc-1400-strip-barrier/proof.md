# A logarithmic spectral barrier for planar commuting projectors

## Statement and conventions

Consider [PC-1400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1400). Write
\[
 H=\sum_a w_a(1-P_a),\qquad P=\prod_a P_a,\qquad
 0<w_a\le J,\quad [P_a,P_b]=0 .
\]
Here the $P_a$ are orthogonal projections. Suppose $\operatorname{rank}P\ge 2$. Use a two-dimensional spin lattice with uniformly bounded site dimensions, interaction diameters and number of terms meeting a site. Dimensions are at least two. Take a rectangular grid with open or periodic boundaries. The proof also works on sublattices of bounded density with a connected local gate graph. Local unitaries on adjacent sites and individual spins are allowed. There is no bound on the length of a finite word in the first theorem.

**Theorem 1.** There is a finite circuit of these unitaries, without extra spins, whose product commutes with $P$, sends some unit vector in its range to an orthogonal vector there, and has the following property for every input in that range. At each prefix, all but at most $C(1+\log N)$ of the checks are certainly satisfied, with the possible exceptions in a fixed set for that prefix. Here $N$ is the number of sites and $C$ depends only on the locality bounds. Thus even the top of the occupied energy spectrum is at most $CJ(1+\log N)$. The same proof permits continuous motion during the elementary gates.

This excludes a positive power barrier for the finite-sequence, exact-return question, whether one measures the maximum expectation or spectral support. No hypotheses on stability, kernels of local reductions, or ranks of those reductions are needed. Consequently restricting to perturbatively stable families does not change this impossibility. As in the source's test, corruption means changing some pure ground state. This includes a memory whose ground space encodes exactly one qubit. If there are several, a nontrivial action somewhere on the code is tested, without specifying a protected subsystem.

**Length qualification.** [Landon-Cardinal and Poulin](https://arxiv.org/abs/1209.5750), Eqs. (2)–(4) and the surrounding text, impose polynomial length and use expected energy, local channels with a finite memory and a relaxed endpoint. The card does not specify this length restriction. Theorem 1 is for arbitrary finite length. The [length analysis](length.md) and [quantitative exact-transfer refinement](exact.md) address polynomial length separately. In particular, no polynomial-length exact-return attack can require large peak expectation if a constant extra three-state memory is allowed. A finite-length theorem alone cannot certify a short thermal process.

## 1. Finding the strip

A region is invisible if $PXP$ is scalar on the code for every operator supported there. A union of invisible regions, no two met by the same check, is invisible. For a product of operators on the different regions, insert $P$ between the factors. Indeed the product of checks meeting the first region can move to the right of its operator from the far right, and every other check can move there from the left. Repeat and use linearity.

Partition columns into alternating colours of strips of bounded width, each wider than the interaction range. On a circle take an even number of strips, distributing the short remainder among them. If there are too few columns, take all columns as one strip of bounded width. If all strips were invisible, a region and its complement would both be invisible. For orthogonal ground vectors $u,v$ their reduced states on the complement would then coincide. The Schmidt decomposition yields a unitary on the region carrying $u$ to $v$, contrary to invisibility. Hence a strip $S$ admits a Hermitian tensor product $O$ of single-site matrices with nonscalar $POP$ on the code. Indeed Hermitian product bases span all Hermitian operators over the reals. This is the strip argument behind the logical-operator results of [Haah and Preskill](https://arxiv.org/abs/1011.3529).

Order the sites of $S$ by rows, with ties broken arbitrarily. Any cut in this list splits at most $b=O(1)$ checks, counting only their intersections with $S$. Include the periodic seam if present. For an interval $I$ of the list put
\[
 Q_I=\prod_{a:\ \emptyset\ne \mathrm{supp}(P_a)\cap S\subseteq I}P_a,\qquad
 A_I=Q_I O_I Q_I ,
\]
where $O_I$ retains the factors in $I$. A check disjoint from $I$ commutes with $A_I$. A check included in $Q_I$ fixes $A_I$ on both sides. Only checks crossing one of the two end cuts can fail to commute. At the root $A_S$ commutes with every check and restricts to $POP$ on the code.

Bisect the list recursively. If $I$ has children $L,R$, let $C_I$ be the product of the checks in $Q_I$ meeting both. Then
\[
                 A_I=C_I A_L A_R C_I .                 \tag{1}
\]
Indeed $Q_L$ commutes with $O_R$ and conversely. The $Q$'s need not have disjoint supports outside $S$. Their mutual commutation suffices. The at most $b$ factors in $C_I$ are themselves local. No inverse of any compressed operator is used.

## 2. Exact products of generators

Here are two finite-dimensional facts used for synthesis.

1. Given available one-parameter unitary groups, exponentials of the real Lie algebra generated by their skew-Hermitian generators are **finite products** of available rotations. This statement uses continuous angles. For a proof, the span of all adjoint translates of the generators by finite words equals the generated Lie algebra. It is contained in that algebra by exponentiating the adjoint action, and is invariant under commutators with the generators by differentiation. Choose a basis of such translates. The product of their exponentials has invertible derivative at zero in local Lie-algebra coordinates (use the convergent local Baker–Campbell–Hausdorff series). The inverse function theorem gives all sufficiently small exponentials, and subdivision gives the rest. A translated rotation is a word, a rotation and the inverse word. This argument makes no closure or density substitution.
2. Let $B$ be a separate matrix factor of dimension $d\ge3$. Suppose $iD\otimes X$ is available for each traceless Hermitian $D$ on $B$ and each of several Hermitian letters $X$, including the identity. Then $iD\otimes Y$ is generated for every Hermitian $Y$ in their unital associative algebra. In the complexification use off-diagonal matrix units. For three distinct indices
\[
 [e_{ij}\otimes X,e_{jk}\otimes Y]=e_{ik}\otimes XY.
\]
All off-diagonal units times all words follow by induction, and commuting with $e_{ki}\otimes 1$ gives the diagonal differences. Skew-Hermitian elements of the complexified algebra belong to the original real algebra, since its elements and $i$ times its elements are respectively skew-Hermitian and Hermitian. This is a product rule even for singular and noncommuting letters.

## 3. A physical register and local routing

Take a bounded block $B$ well outside the interaction neighbourhood of $S$ and containing the full support of a nonidentity check $P_*$ there. Enlarge to dimension at least three. Such a block exists if the transverse size is large and a site far away is acted on by a nonidentity check. An untouched site already gives a one-site logical flip. If the transverse size is bounded, the same strip proof runs along the long direction with the two axes exchanged, so the transverse direction can be taken large. Bounded systems can be absorbed into the constant. On an irregular array, if all spins lie in a bounded-width band, take alternating strips in the other direction. Identity checks can be dropped.

All the $A_I$ and the crossing checks in (1) act away from $B$. A completed rotation about $iD\otimes A_I$ can disturb only checks meeting $B$ or crossing an endpoint of $I$. For a factor of $C_I$ in place of $A_I$ only the first exceptions occur.

We will need gates on a bounded number of possibly distant spins. They can be performed exactly by adjacent gates, at every prefix acting on at most $O(1+\log N)$ spins in total, with all intermediate helper spins restored at completion. For a two-end gate split a shortest connecting path in half. Arbitrary gates on the first end and the midpoint and on the midpoint and the second end generate the full unitary group on the triple. One proof complexifies the Lie algebra. Commutators give $X\otimes[Y,Z]\otimes W$ for arbitrary matrices. These span all tensors with traceless middle factor. To get the missing middle identity take a traceless diagonal $F$ with $\operatorname{tr}F^2>0$ and commute $X\otimes F\otimes W$ with $X'\otimes F\otimes 1$. Subtract the traceless-middle part. This gives all traceless first factors times identity times $W$, and identity first factors are already available. Fact 1 therefore implements the end gate tensored with the identity on the midpoint. Recurse. In any prefix, completed half-path gates touch only the triple, and just one half-path call is unfinished. This proves the logarithmic support count. Bounded multi-spin gates reduce to two-spin gates on those spins by the same overlapping-algebras argument. No clean workspace or product input is needed.

## 4. Synthesis and the count for every prefix

At a leaf the desired rotation on $B$ and the bounded neighbourhood of one site uses the routing lemma. At an internal node, take the two child letters, the individual crossing projectors and identity. Facts 1 and 2 and (1) implement the desired rotation exactly as a finite word of rotations for those letters. Apply the same construction at the root to any real polynomial in $A_S$.

For clarity, fix any prefix of the expanded circuit. At a node, the product of arbitrarily many **completed** calls to either child and to crossing projectors commutes with all checks except those meeting $B$, crossing the two ends, or crossing the middle cut. This follows for the full product because it holds for every completed factor. Only one call can be partway executed. Charge at most three cuts to the node and descend into that call. The recursion has depth at most $\lceil\log_2 |S|\rceil+1$. At the unfinished elementary block use the routing count times the check degree. This bounds the union of exceptions, regardless of word lengths or angles. For a ground input the other checks remain satisfied exactly. Simultaneous diagonalization now gives the claimed spectral bound. This avoids inferring an energy cutoff from a small amplitude.

## 5. Exact change of the memory

Choose an eigenvalue $a$ of $A_S$ present on the code and a distinct one $a'$ there. Let $F$ be the spectral projection of $A_S$ for $a$, a real polynomial by finite interpolation. With $r=\operatorname{rank}_B P_*$ use the traceless Hermitian matrix
\[
 D=P_*-\frac{r}{d-r}(1-P_*).
\]
Here $0<r<d$ by frustration freeness and choice of the check. The circuit for $\exp(i\pi D\otimes F)$ acts on **every** ground vector as $1-2F$ since $P_*$ is satisfied there. The two operators commute with all checks. The equal superposition of orthogonal code eigenvectors at $a,a'$ goes to its orthogonal partner. In particular the physical register need never be factored out of an entangled state. This proves Theorem 1.

The power excluded here concerns a path barrier. No bound on a decoherence time or on how likely the path is in a thermal bath follows.
