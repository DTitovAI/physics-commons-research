# Generic length rigidity from one product per period

Denis Titov · [PC-13030](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13030)

## 1. Statement and dependence on recent work

Write $M_d$ for the complex moduli space of degree $d$ rational self-maps of the projective line up to Möbius conjugacy. Write $f^n$ for iteration, including $f^0=\mathrm{id}$. Define the regular invariant
$$
 D_n(f)=\prod_{f^n(z)=z}(f^n)'(z)
$$
with fixed-point multiplicities and intrinsic multipliers. An overbar on a map means coefficient conjugation.

**Theorem.** Fix $d\ge2$ and any infinite set $S$ of primes. There are a finite subset $P\subset S$ and a proper **complex Zariski-closed** subset $E\subset M_d$, defined over $\mathbb R$, such that for $[f]\notin E$ and **any** $[g]\in M_d$,
$$
 |D_n(f)|=|D_n(g)|\quad(n\in\{1\}\cup P)
 \quad\Longrightarrow\quad [f]=[g]\ \text{or}\ [f]=[\bar g].
$$
Thus equality of the unmarked length spectra suffices. Extra copies at a multiple fixed point have multiplier one. Neither the finite set nor the exceptional set is made effective.

This gives an affirmative answer to [Ji–Xie, Conjecture 1.9](https://arxiv.org/pdf/2309.15382#page=7), also [Xie, Conjecture 5.11](https://arxiv.org/pdf/2511.12111#page=12). The proof **uses as inputs Theorems 1.3 and 7.3(1) of the recent preprint** Zhuchao Ji and Junyi Xie, [A proof of DAO](https://arxiv.org/abs/2612.28537) (version 1). We specify the exact applications in §5. We do not reprove those theorems. We also use the density theorem of Gauthier, Okuyama and Vigny in the form of [Ji–Xie, Theorem 2.2](https://arxiv.org/pdf/2309.15382#page=8).

The use of two independent factors and products is related to my earlier [PC-13028 submission, §2](https://github.com/DTitovAI/physics-commons-research/blob/6496b8e28253cfabe243514b075bc1d32f90eadb/pc-13028/proof.md), concerning finite ambiguity. Here we use the **vanishing** of the whole product at a dense collection of specializations. This forces a dynamical relation, which we classify below. No conclusion of that submission is assumed. The theorem does not answer the [periods one and two question, Conjecture 5.5](https://arxiv.org/pdf/2609.07383#page=29), or the all-maps version of length rigidity.

## 2. The algebraic obstruction

The space $M_d$ is irreducible of dimension $m=2d-2$ and defined over $\mathbb R$. We use its usual geometric quotient description from the space of rational maps. To see regularity of $D_n$, the fixed divisor of the universal iterate upstairs is given by the determinant of its homogeneous lift and the variable point. It has degree $d^n+1$ in every fiber. Locally on the parameter space choose infinity off this divisor and use a monic equation, obtaining a finite free algebra. On the divisor the relative derivative is an endomorphism of a line bundle and hence a regular scalar. The determinant of multiplication by this scalar gives the product, with multiplicities even at nonreduced fibers. These determinants glue and descend by conjugacy invariance, compatibly with the real structure. In particular
$$
 D_n(f)=0 \quad\Longleftrightarrow\quad
 \text{a critical point of }f\text{ is periodic of period dividing }n .
 \tag{1}
$$

Use four independent moduli coordinates $(f,h,g,k)$, omitting brackets when clear. Impose
$$
 D_n(f)D_n(h)=D_n(g)D_n(k)\qquad(n=1\text{ or }n\in S).
 \tag{2}
$$
By Noetherianity a finite subsystem, retaining $n=1$, gives the same closed set. Intersect it with the open set where all four $D_1$ are nonzero and $[f]\ne[g],[k]$ (both inequalities). Call the resulting locally closed set $Z$. We prove that **no component of $Z$ dominates the first factor**.

Indeed, if one did, over the generic point of $M_d$ take a closed point of its nonempty fiber. Its residue field is finite over $\mathbb C(M_d)$. After another finite extension choose actual representatives of all four classes and mark the $m$ critical points of each map with multiplicity. This is possible over the algebraic closure and only finitely many coordinates are needed. Normalize an open of $M_d$ in this extension and shrink. We obtain a smooth irreducible complex quasi-projective base $B$ of dimension $m$, algebraic families and markings on it, and a dominant generically finite map $B\to M_d$ given by $f$. All parameters land in $Z$. We may take the first projection finite étale over a nonempty open after shrinking that open. The other projections have no prescribed ranks.

**Special parameters.** Break an increasing sequence in $S$ into blocks of $m$ distinct primes. In each block take maps with $m$ disjoint superattracting cycles of these exact periods. Their union, even after dropping any finite initial segment of blocks, is Zariski dense by the density theorem in §1. Each such map has exactly one simple critical point in each cycle, exhausting the ramification count. Pulling back to $B$ preserves density since every nonempty open in $B$ maps onto a set containing a nonempty open in $M_d$.

For the first prime $p$ of each block, (1) and (2) give a critical point of **one** of $g,k$ of exact period $p$ (period one is excluded). There are finitely many choices of the map and marking, so for one fixed choice $(a,c)$ the corresponding special parameters are dense in $B$. Their periods $p$ are unbounded. Indeed, for fixed $p$ the condition $D_p(f)=0$ is proper by density with other disjoint blocks. In particular $a$ has nonconstant moduli, since one map has only finitely many periodic critical points. And $c$ is wandering in the generic fiber, since a persistent preperiodicity relation would bound these periods.

We have therefore obtained a dense set where **all** marked points in
$$
 (f,c_1),\ldots,(f,c_m),(a,c) \tag{3}
$$
are periodic, with $c_i$ the critical points of $f$. We next establish the generic independence needed to contradict this.

## 3. Two facts about the geometric generic map

Work over an algebraic closure of the function field of $B$. Arguments with branched covers can be made over $\mathbb C$ by transport of algebraically closed fields (both fields have characteristic zero and transcendence degree that of $\mathbb C$ over $\mathbb Q$). The properties used after transport are the following.

* The critical points of $f$ are simple and all their forward orbits, including the initial points, are infinite and pairwise disjoint. For each finite orbit length these are open noncollision conditions on the simple-critical locus, by finite marking. They hold somewhere by the disjoint blocks of §2 with periods above that length. Thus the generic point satisfies every such finite condition.
* For every $r\ge1$, the Möbius centralizer of $f^r$ is trivial. For fixed $r$, on the open where $f^r$ has $d^r+1$ distinct fixed points, mark them on a finite étale cover. A commuting Möbius transformation permutes them and is determined by the images of three. For each nonidentity permutation the prescribed triple determines a regular Möbius transformation on this cover. The conditions on the other points and commutation are closed, and the map forgetting the marking is finite. The complement is nonempty. Take $F(z)=z^d+t$ with sufficiently small positive $t$. Simplicity persists from $t=0$, and infinity is the unique critical fixed point of $F^r$, since zero is not periodic. A commuting transformation is affine. The missing next-to-leading coefficient in the monic centered $F^r$ forces zero translation by coefficient comparison, and $F^r(0)\ne0$ forces the scaling to be one.

**Factor lemma.** Whenever $f^n=U\circ W$ for nonconstant rational maps, $W=\mu\circ f^j$ and $U=f^{n-j}\circ\mu^{-1}$ for a Möbius transformation $\mu$ and $0\le j\le n$.

For $n=0$ this is immediate. For $n>0$ the geometric monodromy on the tree of inverse images through depth $n$ is the full rooted tree group. At depth one the cover is connected, with distinct simple branch values, so the transitive group generated by the branch transpositions is $S_d$. Inductively the projection to depth $n-1$ is onto, since deleting further finitely many values still surjects on the earlier fundamental group. For any critical point $u$, over $f^n(u)$ the only ramification of $f^n$ is simple at $u$. Indeed any ramification would give $f^j(v)=f^n(u)$ for a critical point $v$ and $1\le j\le n$, forcing $j=n,v=u$. This value is unbranched at depth $n-1$. Its inertia thus swaps two children of one parent and fixes every other leaf.

The stabilizer of that parent acts as $S_d$ on its children. Loops in the parent sphere with the inverse images under $f^{n-1}$ of the whole branch set removed project to loops fixing the parent. Upstairs these loops realize the full depth-one group, since the removed finite set contains the branch values of $f$. Conjugating the single swap first by this stabilizer and then by elements moving the parent gives independent full symmetric groups at every parent. This proves the induction.

The fibers of $W$ partition the leaves invariantly. In the full tree group ordered pairs of distinct leaves are classified by common prefix length. If a pair in one class has the shortest such prefix of length $q$, all pairs splitting exactly there are equivalent. Two leaves sharing more than $q$ initial steps are also equivalent by comparison with a third leaf taking a different next step. Hence the partition is precisely by prefixes of length $q$, with the singleton partition allowed separately. It is the partition for $f^{n-q}$. Equal partitions of a general fiber give equal intermediate function fields (equivalently, both functions are constant on one another's general fibers), which proves the lemma.

## 4. Periodic curves, including an arbitrary second map

Here maps and smooth projective curves are over the algebraically closed field of §3.

**Cover lemma.** Suppose $U:C\to\mathbb P^1$ is nonconstant, $H:C\to C$ and $UH=f^rU$ with $r>0$, writing composition by juxtaposition. Then $C$ is rational, and in a coordinate $\mu:C\to\mathbb P^1$ we have $U=f^a\mu$ for some $a\ge0$. One can choose this coordinate so that $\mu H^l=f^{rl}\mu$ for some $l>0$.

Let $L$ be the function field of $C$, with constant field $K$. The subfields
$$
 L_i=K(U)\,(H^i)^*L \subset L
$$
decrease and contain $K(U)$ of finite index in $L$. They stabilize, say at $i=s\ge1$. The field $L_s$ gives $\pi:C\to C'$ with $C'$ smooth projective and $U=U'\pi$. Since $H^*L_s\subseteq L_s$, we have $\pi H=H'\pi$ for a self-map of $C'$, and $U'H'=f^r U'$. Further
$$
 K(U)\, H^* L_s=K(U)\,(H^{s+1})^* L=L_s.
$$
Thus $(U',H')$ is birational onto its image in the pullback $f^r(x)=U'(y)$ in $\mathbb P^1\times C'$. Its degree over $x$ is $\deg U'$, the full generic degree of that pullback. There are no vertical components and the generic fiber is reduced, so $C'$ normalizes the whole pullback, with projection to $x$ given by $U'$.

Let $T$ be the branch values of $U'$. If $f^r(x)$ is outside $T$, the pullback is étale over $x$. Hence $f^r(T)\subseteq T$. Each point of $T$ is preperiodic, while every branch value of $f^r$ is wandering by §3. So $f^r$ is unramified over $T$. At **every** preimage of a point of $T$ the pullback then retains the ramification of $U'$ there, by local change of coordinate. Consequently $(f^r)^{-1}T\subseteq T$, impossible for nonempty finite $T$ by cardinality. Hence $T$ is empty and $U'$ has degree one by Riemann–Hurwitz.

Now $(H^s)^*L\subseteq K(U)$, so $H^s=A U$ with $A:\mathbb P^1\to C$ nonconstant. In particular $C$ is rational by Riemann–Hurwitz. Cancellation yields $f^{rs}=U A$, and the factor lemma gives $U=f^a\mu_0$ for a coordinate $\mu_0$. Put $J=\mu_0 H\mu_0^{-1}$. From $f^a J^i=f^{a+ri}$ we get $J^i=\sigma_i f^{ri}$ by the factor lemma and degrees, where $f^a\sigma_i=f^a$. These deck transformations form a finite group, also when $a=0$. Take $i<j$ with common value $\sigma$. Cancelling $f^{ri}$ gives $J^{j-i}\sigma=\sigma f^{r(j-i)}$. Thus $\mu=\sigma^{-1}\mu_0$ and $l=j-i$ work, as $f^a\sigma=f^a$.

**Self-correspondences.** Every irreducible curve dominant over both factors and periodic under $(f,f)$ is the graph of $f^b$ or its transpose for some $b\ge0$. Indeed on the normalization the two projections semiconjugate the same return map $H$ to $f^r$. Apply the cover lemma to both. Taking a common multiple of the two exponents $l$, the coordinate change centralizes an iterate of $f$ and hence is the identity by §3. The two projections in this one coordinate are iterates of $f$, as asserted.

**Cross-correspondences.** Let $a$ be any degree $d$ map. If an irreducible curve dominant over both factors is periodic under $(f,a)$, then $a$ is Möbius conjugate to $f$. In fact, applying the cover lemma to the first projection and taking a further return, the second projection becomes a rational function $V$ with
$$
 V f^t=a^t V\quad(t\ge1).
$$
The curve $V(x)=V(y)$ is forward invariant under $(f^t,f^t)$ in the sense of inclusion. Each irreducible component dominates both lines, since $V$ is finite, and maps onto a component. Periodic components are among the graphs just classified. The identity $V f^b=V$ forces $b=0$ by degree. Thus every component eventually maps to the diagonal, and a single $N$ works for all components so that $f^N(x)=f^N(y)$ whenever $V(x)=V(y)$. In characteristic zero this gives $f^N=R V$ (the values on all embeddings over $K(V)$ coincide). By the factor lemma $V=\eta f^j$ with $\eta$ Möbius. Cancelling gives $f^t=(\eta^{-1}a\eta)^t$. The graph of $\eta^{-1}a\eta$ is then invariant under $(f^t,f^t)$. The self-correspondence description and its degree $d$ force $\eta^{-1}a\eta=f$.

For two wandering coordinates a nondense orbit in the product would eventually lie in a periodic curve dominant over both lines. Indeed the Zariski closures of successive tails stabilize and the product map is finite and surjective on that stable closure. Its curve components are permuted. A wandering coordinate cannot visit any finite set infinitely often, ruling out vertical or horizontal periodic components visited by the orbit. The classification therefore excludes nondensity for two different critical points of $f$, since their orbits are disjoint. For a critical point of $f$ paired with $c$ of §2 it excludes nondensity because $[a]\ne[f]$. This proves pairwise dynamical independence in (3), even geometrically, in the sense of [Ji–Xie, pp. 4–5](https://arxiv.org/pdf/2612.28537#page=4).

## 5. The contradiction and descent

Both $f$ and $a$ have a wandering critical point in the geometric generic fiber, so neither is exceptional in the sense of Ji–Xie. For clarity, a finite quotient of an unramified elliptic endomorphism or a monomial is postcritically finite. If $R F=G R$ with $F$ such a source map and $z$ a wandering critical point of $G$, the orbit of a lift $w$ avoids every critical point of $F$, since those are preperiodic. Local degrees then give
$$
 e_R(F^i w)= e_{G^i}(z)e_R(w)>1\qquad(i\ge1),
$$
impossible at infinitely many points. In the other direction, a map semiconjugating onto a monomial has a totally invariant set above zero and infinity with at least two points. Riemann–Hurwitz bounds its size by two, forcing a monomial in suitable coordinates, also postcritically finite.

Apply [Ji–Xie, Theorem 1.3](https://arxiv.org/pdf/2612.28537#page=5) on the smooth base $B$ to the $m+1$ marked families in (3). In detail,

1. Both underlying families are non-isotrivial by §2 and dominance. All markings are generically wandering, hence active by the DeMarco criterion recalled on p. 4 of that preprint.
2. Pairwise independence was proved in §4.
3. For every nonempty subcollection of at most $m$ indices, the product of the one-pointed moduli maps has image dimension at least the size of that subcollection. If it contains any marking of $f$, forgetting everything except the unmarked $f$ already gives dimension $m$. The only other possibility is the singleton $(a,c)$, of image dimension at least one.

Hence **each** wedge of $m$ of the $m+1$ bifurcation currents is nonzero. This is precisely [condition (7.1)](https://arxiv.org/pdf/2612.28537#page=52). All maps have degree $d$, and $m=2d-2\ge2$. By [Theorem 7.3(1)](https://arxiv.org/pdf/2612.28537#page=57) of that preprint, simultaneous preperiodicity is not Zariski dense. This contradicts §2 and proves the claimed nondominance. We use the complex assertion, with no small-height or number-field hypothesis.

Let $E$ be the union of $\{D_1=0\}$ and the Zariski closure of the first projection of $Z$. It is proper by nondominance and irreducibility, since there are finitely many components and $D_1$ is nonzero on the disjoint-cycle examples. It is defined over $\mathbb R$ by conjugation invariance of the equations, open conditions and projection. Take the finite subsystem of §2. For $[f]\notin E$, equality of absolute products there puts $(f,\bar f,g,\bar g)$ in (2), with every $D_1$ nonzero. It cannot lie in $Z$, forcing one of the two asserted conjugacies. This proves the theorem.
