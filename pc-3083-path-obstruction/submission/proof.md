# An obstruction to bounded-round W preparation on a path, and a grid space lower bound

Denis Titov · Independent researcher · [PC-3083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3083)

## 1. Claim and model

**Theorem.** Fix a quantum depth bound $d$. On the grid of the question, exact deterministic preparation of the row state $W_N$ requires
$$
                 Q=\Omega_d(N\log\log N)
$$
total qubits for large $N$. In particular the answer to the stated linear-workspace question is **no**. This is a proposed proof for independent review. The sharp order between this and $O(N\log N)$ is left open.

The grid has a fixed set of qubit sites, including the ancillary sites. Reset and reuse are allowed. Gates, measurement choices and classical control can vary by history. As usual the elementary circuit measurements are local, and no bound is placed on the classical computation or broadcast range. No probability lower bound on a positive branch is imposed. We use neither a restriction to Clifford gates nor an assumption about a local decoder. This argument is specific to exact preparation, with all branches required to work.

We prove a path result. The parties form an ordered line. Initially they share independent maximally entangled pairs between successive parties with aggregate Schmidt dimension at most $D$ at each cut, and may have local pure ancillas. In a round every party applies a local instrument selected using the preceding transcript. Then all outcomes may be broadcast. This includes arbitrary local dimensions and local processing. A round with a single outcome per party is allowed. We include the final corrections and local disposal as rounds. All instruments can be refined to single Kraus operators per outcome. Private histories may be included in the refinement and ignored by the original controls. For an exact pure target, every positive refined branch has the target on the outputs, by positivity. A final local projection of all leftover systems in product bases therefore leaves the target on every nonzero branch.

**Path assertion.** With $R$ rounds, if every party is to hold a nonempty part of one exact W state, then the number $L$ of parties satisfies
$$
                     \log L \le C_R (D+1)^{c_R} .                 \tag{1}
$$
Positive constants here and below need not be small. Each party can hold several output qubits. Only nonzero amplitudes of the singleton terms matter.

To see the grid implication, count available horizontal bonds across the $N-1$ cuts between consecutive output columns. Their sum is at most $Q$, since each left site supplies at most one such bond. At least half the cuts have at most $b=\lceil 2Q/(N-1)\rceil$ bonds. Use those cuts as party boundaries, including the outer columns in the two end parties. Each party has an output. Supply $2db$ Bell pairs per boundary. In a circuit layer, teleport one input of each crossing gate to the other party, apply the gate there after correction, and teleport the corresponding output back. Disjoint gates can be handled in parallel. Fixed unused pairs can be discarded. This costs a bounded number of rounds per layer, including correction and broadcast. Thus $L\ge (N-1)/2$, $D=2^{2db}$ and $R=O(d+1)$. Taking another logarithm in (1) proves the claim. The proof uses a bound on available sites, without charging a reused qubit as a new site.

## 2. The interval representation

All spaces are finite dimensional over $\mathbb C$. Products of matrix **spaces** denote linear spans of all compatible products, in chronological order from right to left. An actual product of chosen matrices is called a product, separately from its span.

Write a nonzero pure state on the line in open-boundary matrix-product form, matrices acting from left to right on column vectors. At each cut use a minimal bond space, of dimension the Schmidt rank. The space of an interval is the span of matrices obtained by contracting its physical legs against bras. It is the product of the site spaces, since product bras span. Minimality means the possible left vectors span the whole cut space, and the possible right covectors span its dual. These facts follow by taking bases for the spaces of suffix states obtained by prefix contractions. In any representation one can equivalently restrict to reachable vectors and quotient by vectors killed by all suffixes. Minimal representations differ only by changes of basis at the cuts, since the resulting spaces are canonically identified with those suffix spaces.

Fix a round. At a site with old matrix space $S$, each local outcome gives a subspace $S_o\subset S$ by physical contraction after its Kraus map. Then
$$
                              \sum_o S_o=S .                     \tag{2}
$$
Indeed the row spaces of the Kraus maps span the input dual by completeness. The same applies to an interval, regarding every tuple of local outcomes as one outcome. For a word of outcomes on an interval to have a nonzero extension to the whole line it suffices that its matrix space be nonzero. Minimality on its two sides allows a nonzero scalar contraction, and (2) supplies exterior outcomes preserving a nonzero contraction. These observations use that no choice *within* this round depends on another party's fresh outcome.

We use finite outcome families, as for finite circuits. A spanning subfamily suffices throughout. For instruments given by outcome densities with an almost-sure success convention, one may take countably many independent samples at each party relative to a scalar dominating measure, with a Kraus refinement. Almost surely their row spaces span, by (2) in the essential-span sense and finite dimension. For every tuple of sample indices a nonzero history admits successful continuation almost surely, by the product reference measure and the Born density. Intersect these countably many events and retain finite spanning subfamilies. Repeat at the selected history. This also explains why choosing a nonzero branch is legitimate.

Call a run of cuts **split** if in suitable bases its spaces between consecutive cuts are exactly
$$
       \bigoplus_{\alpha} \operatorname{Hom}(H_{k,\alpha},H_{k+1,\alpha})
                              \otimes I_{m_\alpha},              \tag{3}
$$
on bonds $\bigoplus_\alpha H_{k,\alpha}\otimes\mathbb C^{m_\alpha}$. Each displayed factor has positive dimension. Different summands vary independently. Products preserve this description on skipping cuts. Initially all internal cuts are split, with one summand and multiplicity one, by the independent entangled pairs. Ranks never increase across a cut in a fixed local branch.

**One-round lemma.** For any $m\ge 2$, a split run with sufficiently many cuts admits a nonzero branch of the next round with a split run of $m$ of those cuts in the new minimal representation. It suffices to have $F_D(m)$ cuts with
$$
        \log F_D(m) \le C(D+1)^c \log(2m)                       \tag{4}
$$
for absolute constants. We prove this in Sections 3–6.

This implies (1) by iterating the threshold (4) a fixed $R$ times backwards from $m=2$, starting with $L-1$ internal cuts. In a final W state any interval between distinct internal cuts with nonempty interior has a rank-two bond on each side. The transfer space is
$$
                  \operatorname{span}\{I_2,E_{21}\}.
$$
The bond bit records whether the excitation has occurred. A vacuum string passes the bit through, and a singleton raises it once. Both left and right states are independent on each internal cut. This space cannot have form (3), even up to unrelated invertible changes of input and output bases. Indeed an invertible element forces matching block sizes, and dimension two then forces two scalar blocks. The diagonal two-dimensional space has two distinct lines of singular matrices. The W space has just one. This contradiction rules out exact success on every branch.
## 3. Rank selection and compression

First thin the split run to cuts with identical tuples of factor dimensions in (3), using at most $(D+1)^D$ types. Regard the intervening intervals as sites. Thus the space before this round on every new site is
$$
        B=\bigoplus_\alpha M_{d_\alpha}(\mathbb C)\otimes I_{m_\alpha}
             \subseteq \operatorname{End}(V),\qquad \dim V\le D .
$$
At each site use (2), with subspaces allowed to depend on the site.

For a nonzero word on any consecutive sites define its **rank** as the maximum rank of an individual product of matrices, one from each prescribed subspace. This is positive since the products span the word space. A generic product simultaneously attains the maxima in every block, since nonvanishing of finitely many nonzero minors is a dense open condition on a product of linear spaces. We always use genericity over complex coordinates, without conjugating those coordinates. No physical postselection on such matrices is performed.

For a window of sites take the least rank of a nonzero word on **any nonempty subinterval** in it. This integer lies in $[1,D]$ and can only rise on restriction. For any integer $b_0\ge2$, starting with $b_0^D$ sites, find a window of minimum $r$ with $b_0$ consecutive disjoint subwindows all of minimum $r$. Indeed subdivide into $b_0$ equal pieces, descending into one of strictly higher minimum whenever possible. There are at most $D-1$ descents. Use a minimizing word in each piece. Taking alternate pieces ensures nonempty gaps. Thin again to words with the same tuple of generic ranks in the simple blocks, with at most $(D+1)^D$ types. These disjoint words are the anchors. Their internal outcomes are fixed.

Write $i^-,i^+$ for the cuts just before and after anchor $i$. Its actual generic product factors as
$$
        a_i=I_i P_i,\qquad P_i:V\twoheadrightarrow K,\quad
        I_i:K\hookrightarrow V,\quad
        K=\bigoplus_{r_\alpha>0}\mathbb C^{r_\alpha}\otimes\mathbb C^{m_\alpha},
        \quad \dim K=r .
$$
Here $r_\alpha$ is the generic rank in the multiplicity-free factor. Choose the factorizations blockwise with identity on multiplicities. Write $B_0$ for the corresponding full block algebra on $K$.

For any two anchors $i<j$, prescribe an outcome word between them, including the fixed intermediate anchors. Let $S(x,y)$ denote the span of transfers between cuts $x,y$ for the prescribed word. The compressed space is
$$
       C_{ij}=P_j S(i^+,j^-) I_i \subseteq B_0 .
$$
Either the whole word including both end anchors has zero space, or $C_{ij}$ contains an invertible matrix. Indeed in the latter case the through-product has generic rank at least $r$ by the window minimum, at most $r$ by either anchor, hence exactly $r$. With the anchor products fixed generically, the intermediate product can still realize this rank. More explicitly, nonvanishing of a selected minor is a polynomial condition in the matrices of the anchors and the gap. Some coefficient as a polynomial in the gap variables is nonzero. Require this coefficient to stay nonzero on the anchor choices. There are only finitely many requirements, so take all of them together. The zero case gives $C_{ij}=0$.

Call a gap between consecutive anchors admissible if its compressed space contains an invertible. As its outcomes vary the spaces sum to $P_{i+1} B I_i=B_0$, by (2), the nonempty gap and the blockwise ranks. Moreover the invertibles in these spaces span $B_0$, since a linear space containing an invertible is spanned by its invertibles (add a generic multiple of that invertible). Admissible gaps can be chosen independently. For $i<j<k$,
$$
                       C_{ik}\supseteq C_{jk} C_{ij},             \tag{5}
$$
since the fixed $a_j$ is an allowed contraction at the middle anchor. Thus a chain of admissible gaps transmits an invertible on $K$, so the original whole word is nonzero. Conversely a zero gap kills any longer word containing its two bounding anchors.

## 4. Why the compressed algebra splits

On an interval of at least two anchors consider the maximum dimension of $C_{ij}$ over any two distinct anchors in order and all admissible gap choices there. This is between one and $D^2$ and can only drop on restriction. Starting from $2(2p)^{D^2}$ anchors, the same subdivision argument supplies a window of maximum $s$ containing $2p$ disjoint successive subwindows with that same maximum (each has at least two anchors). Every child tested has size at least two.

In each alternate subwindow choose two anchors and intervening outcomes attaining $s$. This gives $p$ disjoint chunks with compressed spaces of dimension $s$. No outcomes connecting the chunks have yet been fixed. For adjacent chunks with spaces $U,V'$ in left-to-right order, choose invertibles $u\in U,v\in V'$. Let $g$ be any invertible in the compressed space between the end of the first chunk and the start of the second, for any admissible connecting word. By (5) and the bound $s$,
$$
                  V'g u=v g U=V'g U .
$$
Indeed the first two spaces each have dimension $s$, and both are in the third, of dimension at most $s$. Consequently
$$
       A=Uu^{-1},\qquad v^{-1}V'=gAg^{-1},\qquad A^2=A .        \tag{6}
$$
For the last equality multiply the displayed spaces on the left by $g^{-1}v^{-1}$ and on the right by $u^{-1}$. In particular $A$ is a unital algebra. The possible $g$ span $B_0$: select one invertible from each elementary connecting gap and take products. These lie in the corresponding compressed spaces by (5) and the products span $B_0$ by multilinearity. For one fixed $g_0$, all $g_0^{-1}g$ normalize $A$ and span $B_0$.

Here is a direct justification that $A$ is a direct sum of full matrix algebras with multiplicities on $K$. In each simple coordinate space $\mathbb C^{r_\alpha}$ of $B_0$, the sum of all minimal nonzero invariant subspaces for $A$ is nonzero and invariant under all these normalizers. Their span acts by every matrix there. Hence the sum is the whole coordinate space. It contains a direct sum decomposition into simple modules, by successively adding simple subspaces not yet contained in the sum (their intersections with that sum are zero). Repeat for multiplicities.

For clarity, on a list of pairwise inequivalent simple complex modules the algebra acts by independent arbitrary matrices. To see this, prescribe images of successive basis vectors, listing a basis once per module type. By induction the first $k-1$ images range over the whole direct sum of their target copies. With these images zero, possible last images form an invariant space. If it is zero, the last image is an intertwining linear function of the preceding images. Maps between inequivalent simple modules vanish and self-intertwiners are scalar, by kernel and image and the existence of a complex eigenvalue. Evaluating at the identity would express that last vector as a linear combination of earlier vectors of its own basis. Otherwise the last images fill the simple module, proving induction. Equivalent copies can be identified. This proves the assertion without a semisimplicity assumption on the original outcome spaces.

Now fix any admissible connecting words. Mark the first anchor of each chunk. Between any two marks the compressed space has dimension exactly $s$, by (5) and the intervening first chunk. Take the first mark as reference, and choose coordinates at successive marks by transporting along one invertible in each consecutive compressed space. All marked-pair spaces now contain the identity. By (5) and equal dimensions they coincide with a single algebra $\mathcal A$. Indeed extension left or right by one marked interval contains the old space and has the same dimension. For the first two marks the space before transport was $gU$ for an invertible connecting $g$ by dimension, with a possible transport $gu$. Thus $\mathcal A$ is conjugate to $Uu^{-1}$, and after one common change of basis we have
$$
           K=\bigoplus_\beta H_\beta\otimes \mathbb C^{q_\beta},
          \qquad \mathcal A=\bigoplus_\beta
                         \operatorname{End}(H_\beta)\otimes I_{q_\beta}.
                                                                    \tag{7}
$$
All coordinate changes at a mark act inversely on $I_i,P_i$ so their product is unchanged.
## 5. Removing the auxiliary contractions

This step matters because the $a_i$ were generic contractions used in linear algebra. They were never fixed as instrument outcomes. All physical output legs of every anchor must still be available.

Let $a,b$ denote the first and last **marks**. For a cut $x$ strictly inside them put
$$
 U_x=S(a^+,x) I_a,\quad Z_x=P_b S(x,b^-),\quad
 E_x=\sum_{u\in U_x}\operatorname{im}u,\quad
 N_x=\bigcap_{z\in Z_x}\ker z .
$$
Here $U_x$ maps $K$ to the old bond at $x$, and $Z_x$ maps that bond to $K$. We will use cuts with spare marks on either side. All transfers are for the chosen physical outcome word, with the full matrix spaces retained. We have $Z_x U_x\subseteq\mathcal A$.

**Reach and observation.** If there is a mark $h$ strictly between $a$ and $x$, then
$$
             S(h^-,x)V\ \subseteq\ E_x .                         \tag{8}
$$
Indeed choose a transfer $T\in S(a^+,h^-)$ with $P_h T I_a$ invertible. For the fixed generic anchor product, $a_h T I_a$ has rank $r$. Keep $T,I_a$ fixed and vary the individual matrices of the word at anchor $h$. For a dense set of products $A_h$, the map $A_h T I_a$ still has rank $r$ by a minor, so its image equals $\operatorname{im} A_h$ by the rank maximum. Multiplication by any transfer from $h^+$ to $x$ now gives (8) for those products. Their span is the entire anchor space by density and multilinearity. This proves (8). In the reverse direction, if $h$ is strictly between $x$ and $b$, then
$$
                  S(x,h^+) N_x=0 .                               \tag{9}
$$
Use a transfer $T'$ with $P_b T'I_h$ invertible. For dense $A_h$, the row spaces of $P_b T'A_h$ and $A_h$ agree. This proves (9) by the same span argument.

For a nonzero completion of the word, the actual reached vectors at $x$ therefore lie in $E_x$, and all suffixes kill $N_x$. Transfers from $x$ to $y>x$ send $E_x$ into $E_y$ and $N_x$ into $N_y$ by multiplication. We can represent the actual state across these cuts using
$$
                          F_x=E_x/(E_x\cap N_x).
$$
No assertion of minimality has been used at these new bonds.

**Coordinates on the quotients.** Embed $F_x$ into a tuple of copies of $K$ by $w\mapsto (zw)_z$ for a basis of $Z_x$. The image is the sum of the images of the column maps $(zu)_z$ for $u\in U_x$. By (7), these maps are block diagonal with multiplicity identities. In particular
$$
             F_x=\bigoplus_\beta L_{x,\beta}\otimes\mathbb C^{q_\beta}
$$
in these coordinates. Here $L_{x,\beta}$ is the span of all the columns of the stacked $\beta$ matrices, ignoring the multiplicity identity. The induced $U_x$ maps act by columns with those identities, and $Z_x$ by rows with those identities, since the latter are coordinate projections or their linear combinations. All factors occur, as $Z_x U_x$ spans $\mathcal A$ by interval multiplication. For any $X\in S(x,y)$, the products $Z_y X U_x$ belong to $\mathcal A$. Equivalently $Xu\in U_y$ for each $u\in U_x$. Since the columns of $U_x$ span in every factor, $X$ on the quotients acts by maps $L_{x,\beta}\to L_{y,\beta}$ with multiplicity identities. For example a column vector in the $\beta$ factor tensored with an arbitrary multiplicity vector is sent to the corresponding column for $Xu$ tensored with that same vector. This gives the inclusion in (3).

**Fullness.** Take retained cuts $x<y$ with four spare marks $h_1<i<j<h_2$ strictly between them. The space $S(x,y)$ contains
$$
        \big[S(j^+,y) I_j\big]\ \mathcal A\ \big[P_i S(x,i^-)\big] .   \tag{10}
$$
Use the two fixed products at $i,j$, letting everything between vary. The left bracket is contained in $U_y$ because the compressed link from $a$ to $j$ contains the identity. Its images span $E_y$: apply (8) with starting mark $j$ and intermediate mark $h_2$, and note that every image from $U_y$ passes $h_2^-$. The right bracket is contained in $Z_x$ using the identity on the link from $i$ to $b$. Its common kernel is $N_x$ by (9) ending at $i$ with intermediate mark $h_1$, since all maps in $Z_x$ pass $h_1^+$. Thus on the quotients the left columns span each $L_{y,\beta}$ and the right rows span each $L_{x,\beta}^*$. Inserting one matrix unit in one block of (7) at a time in (10) gives every required outer product, with all other blocks zero. This proves equality in (3).

## 6. Boundary reduction and counting

Take $M=m+2$ retained cuts, each immediately before a mark, with at least four spare marks between successive cuts and at least two spare marks before the first and after the last, besides $a,b$. For instance $p=6M+10$ marks suffice. The chosen word has a nonzero transfer by (5). Extend it to a nonzero outcome of the full round by (2) and old minimality. In Section 5 the spaces between retained cuts are split, but the exterior outcomes may restrict the boundary vectors.

For precision, consider any representation with (3) and arbitrary external left vectors and right covectors. After passing the first complete interval, the span of reached vectors at an interior retained cut $x$ is
$$
                 \bigoplus_\beta L_{x,\beta}\otimes T_\beta ,
$$
where $T_\beta\subseteq\mathbb C^{q_\beta}$ is the span of the multiplicity coefficients of all left boundary vectors in that block. This follows by applying individual matrix units, and subsequent full intervals preserve the same $T_\beta$. Similarly suffix covectors span $\bigoplus_\beta L_{x,\beta}^*\otimes T'_\beta$ with fixed $T'_\beta$ in the multiplicity dual. In the minimal representation the new multiplicity is the rank of the natural pairing of $T_\beta$ with $T'_\beta$. Delete blocks of rank zero. At least one remains because the state is nonzero. The quotient changes the same multiplicity space at every interior cut, so the independent full matrix spaces on the first factors remain full. Dropping the two outermost cuts leaves $m$ split cuts, as required.

For the length accounting one may use
$$
 T=(D+1)^D,\qquad H=2(2p)^{D^2},\qquad b_0=2TH+2,\qquad
 F_D(m)=T(b_0^D+1).
$$
Thinning leaves at least $b_0^D+1$ cuts, hence enough sites for the rank selection. Alternation and thinning of anchors leave at least $H$ of them. The dimension selection then gives $p$ marked chunks. This proves (4), for example with exponent $c=4$. Iteration gives (1), completing the proof.

## 7. Comparison and checks

* [Buhrman et al., Section 4.2](https://arxiv.org/abs/2307.14840) give the exact grid upper comparison. [Piroli, Styliaris and Cirac](https://arxiv.org/abs/2403.07604) address approximation. The singular-line test here is not robust to approximation.
* [Liu, Chen and Ma](https://arxiv.org/abs/2509.17014) give a linear ancilla lower bound for shallow adaptive W preparation. [Luo, Chen and Ma, Section V](https://arxiv.org/abs/2608.01144) discuss the resource gap for Dicke preparation. Our conclusion concerns the fixed grid and output geometry of PC-3083. It makes no assertion of a superlinear bound with arbitrary connectivity.
* [Sahay and Verresen](https://arxiv.org/abs/2404.16753) study one-round measurement preparation of matrix product states. Our argument uses full interval spaces and repeated branch selection, with no requirement of a translation-invariant tensor or specified unitary feedback.
* [Earlier submission #637](https://github.com/OpenRSI-Foundation/physics-commons/issues/637) proves a stronger logarithmic cost under extra resource and readout assumptions. We keep the idea of counting inexpensive cuts, but replace the stabilizer and readout argument with the multiple-round interval lemma. We do not infer the unrestricted logarithmic cost from the restricted result.

The accompanying arithmetic checks exercise specific degeneracies. The general proof is mathematical. The constructive Lean milestone does not certify a negative answer.
The distinction between an uncharged LOCC stage and a bounded number of broadcasts is material. See the W construction in [Piroli, Styliaris and Cirac, 2021, supplement](https://arxiv.org/abs/2103.13367) and the discussion of sequential alternation in Buhrman et al. For constraints on tensor fusion and extensions beyond single-step fusion see also [Preparing matrix product states via fusion](https://arxiv.org/abs/2404.16360). The interval proof above starts anew at each previous transcript and counts the rounds themselves.
