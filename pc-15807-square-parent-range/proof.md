# Which square sizes give a unique gapped PEPS parent? A criterion and a noncomputable minimum

[Physics Commons PC-15807](https://openrsi.foundation/openrsi-physics/commons/p/PC-015807/)

## 1. Results and interpretation

Use the actual boundary images of the given tensor, without minimizing its virtual dimension. The physical dimension is $d$ and the virtual dimensions are finite. Write $G_R=\operatorname{im}\Gamma_R$, $P_R$ for its orthogonal projector and $h_R=I-P_R$. The same notation is used for arbitrary finite patches. Extend operators by identity outside their patches. Write $H_n$ for the sum of $h_R$ over the $n$-squares on a square torus of side $L$, with each translate counted once. A working size means a nonzero torus vector, unique ground state and uniform positive gap for all sufficiently large $L$. Equivalently the gap condition means a positive lower bound on the orthogonal complement, vacuous when it has dimension zero. Small tori with wraparound self-identifications do not enter.

The answer has three parts.

* A scalar tensor contraction criterion gives the set of working sizes and the minimum for arbitrary tensors (Section 2). It is an asymptotic characterization.
* There is **no algorithm** deciding nonemptiness in general. Even with a guaranteed upper bound $s+1$ and a known nonzero product PEPS on every torus, the minimum can encode an undecidable choice between $2$ and $s+1$ for any fixed $s\ge2$. All canonical parents in this second construction commute term by term, and every nonzero energy is at least one (Section 3).
* For a tensor injective on an $r$-square, existence reduces to a single size $r+1$. An exact additional condition is a variance inequality involving only the block Gram matrices and the virtual edge pairs. A finite sufficient test uses angles of subspaces on at most three blocks at a time. The least size always lies in $[1,r+1]$ when it exists (Sections 4–6).

The distinction between a formula with a limit and a terminating finite decision rule is essential here. The undecidability examples have variable finite dimensions and zero-one entries. They are not normal tensors.

## 2. General characterization by scalar contractions

Compute $P_R$ from the columns of the finite tensor, for instance as $\Gamma_R(\Gamma_R^*\Gamma_R)^+\Gamma_R^*$ with the Moore–Penrose inverse. For each fixed $n$ and $L>2n$, order the translates lexicographically and contract the following closed networks. Use $V=L^2$ and $D=P_V^{\rm loc}\cdots P_1^{\rm loc}$, with $P_i^{\rm loc}$ the projector of translate $i$. Put
$$
 N_L=\|\operatorname{PEPS}_L(A)\|^2,\qquad
 a_{n,L}=
 \begin{cases}
 1 & N_L=0,\\
 \operatorname{Tr}[(D^*D)^{V^2}]-1 & N_L>0,
 \end{cases}
 \qquad
 b_n=\limsup_{L\to\infty}a_{n,L}^{1/V^2}.
 \tag{1}
$$
The positive case uses a closed stack of $2V^2$ sweeps of fixed local tensors. The subtraction is exact. Roundoff in that subtraction is not certified by (1). No eigenvalue of a many-site Hamiltonian is an input. For algebraic tensors each finite contraction and the zero test are effective.

**Criterion.** We have $0\le b_n\le1$. The tensor qualifies exactly when $\inf_{n\ge1} b_n<1$. The least size, with infinity allowed, is
$$
 n_* = 1+\sum_{n\ge1}{\bf1}_{\{b_n=1\}}.
 \tag{2}
$$
If $b_n<q<1$, the gap at that size is eventually at least $(1-q)/4$. One must take the large-volume test separately at fixed range.

**Proof.** For $N_L>0$ let $\omega$ be the normalized PEPS, fixed by all projectors. On $\omega^\perp$ put $\rho=\|D|_{\omega^\perp}\|^2$ (zero on a zero space). The operator $D^*D$ fixes $\omega$ and is positive. Hence
$$
 \rho\le a_{n,L}^{1/V^2}\le d^{1/V}\rho .
 \tag{3}
$$
A second common fixed vector implies $\rho=1$. To relate the contraction to energy we give the estimates of the [detectability lemma and Gao converse, Anshu–Arad–Vidick, Lemmas 2 and 4](https://arxiv.org/abs/1602.01210).

For a unit $v$ set $v_0=v$, $v_i=P_i^{\rm loc}v_{i-1}$, $u_i=v_{i-1}-v_i$, and $E=\langle v,H_n v\rangle$. Then $F=\sum_i\|u_i\|^2=1-\|Dv\|^2$. Since $u_i$ is in the range of $h_i$,
$$
 F/2\le 1-\operatorname{Re}\langle v,Dv\rangle
 \le \sum_i|\langle h_i v,u_i\rangle|\le\sqrt{EF}.
$$
Thus $F\le4E$. In the other direction $h_i v_i=0$. Each later commuting projection cannot increase $\|h_i v_j\|$ relative to its preceding value, while a noncommuting one increases it by at most $\|u_j\|$. There are at most $g=(2n-1)^2$ overlapping terms per translate, also when counted in reverse. Squaring the sums and adding yields
$$
 \langle Dv,H_n Dv\rangle\le g^2 F.
$$
A uniform gap $\gamma$ and uniqueness therefore give $\rho\le g^2/(g^2+\gamma)$ because the sweep preserves $\omega^\perp$. Conversely $\rho\le q<1$ forces $E\ge(1-q)/4$ on that unit sphere. Equations (1) and (3) prove the test, including eventual nonvanishing.

For nested patches $R\subset S$, $G_S\subset G_R\otimes\mathcal H_{S\setminus R}$ by cutting tensor legs. Hence $h_S\ge h_R$ after extension. Match one corner of every square to see $H_m\ge H_n$ for $m\ge n$ and large $L$. A working size thus makes all larger sizes work. This proves (2). No monotonicity of the numbers $b_n$ themselves is required.

## 3. Why the minimum cannot be output by a general finite algorithm

We use the periodic domino theorem, [Jeandel, Theorem 4](https://homepages.loria.fr/EJeandel/publis/undec.pdf). It is undecidable whether a finite set of oriented Wang tiles tiles some square torus. This is equivalent to periodic plane tiling by repeating a square, or by taking a common multiple of two axis periods. One can restrict to nonempty sets.

### 3.1 Existence

Take disjoint colour alphabets for a vacuum symbol and the original tiles. A site tensor has a single vacuum entry with all four vacuum colours and one entry of weight one per tile with the prescribed four edge colours and its own physical label. Neighbouring colours are equated by contraction. One may pad all virtual spaces to equal size with unused indices. Every patch image lies in the span of internally valid configurations. In a connected patch with more than one site those are either all vacuum or all tiles.

If there is no periodic tiling, let $Q_R$ project diagonally onto the span of valid $2\times2$ configurations. Even if fixed boundary data give coherent sums of fillings, $h_R\ge I-Q_R$. The diagonal sum of the latter projectors has kernel exactly the vacuum line and is at least one on its complement. Every edge lies in such a square. The vacuum is the whole torus PEPS and is in the kernel of $H_2$. Thus size 2 works.

If there is a periodic tiling, there are arbitrarily large tiled square tori. At every fixed size the vacuum and the nonzero sum over tiled configurations on each sufficiently large such torus are separately in the kernel. To see the second assertion, cut out the square in the contraction restricted to the tile sector. Every remaining boundary column on the square belongs to the original image since its boundary indices select that sector. The two vectors are orthogonal. Hence no size works. This proves undecidability of existence.

### 3.2 Minimum even with existence and a common upper bound promised

Fix $s\ge2$. First recode a tile by a word $(t_0,\ldots,t_s)$ of $s+1$ horizontally matching original tiles. Use the entire word as the orthogonal physical symbol. Its left and right colours are the prefix and suffix of length $s$. Its upper and lower colours are the two lists of corresponding original colours, of length $s+1$. Equal horizontal overlaps force successive words to be successive windows of a row. Equal vertical lists enforce precisely the vertical matches. Projection to the first letter and the sliding-window lift preserve periodic tilability in both directions.

For any row of $n\le s$ words, its leftmost and rightmost exterior colours specify the entire underlying string of length $s+n$: intervals $[1,s]$ and $[n+1,n+s]$ cover it. Consequently each square of side $n\le s$ with fixed exterior colours has at most one physical word filling. Add a dummy tile with fresh distinct left and right colours that match no possible neighbour, so there is always a nonvacuum symbol even if the word set is empty. Such a tile cannot occur in a row of length at least two.

Keep the isolated vacuum as before. On every nonvacuum tile, including the dummy, append to the horizontal colours an extra virtual counter transition
$$
 j\longrightarrow j+1,\qquad 0\le j<s .
$$
Use unit entries for every allowed transition. The counter is absent from the physical label. It cannot go around any periodic row. Therefore **the PEPS is exactly the vacuum product on every torus**, with amplitude one.

For $n\le s$ the square image is exactly the coordinate span of the vacuum square and all valid nonvacuum word squares, including the dummy at $n=1$. Each nonvacuum filling can be lifted with counters starting at zero on each row. The boundary data of this lift determine its physical filling by the two exterior colours and the sector flags. Thus its basis vector itself occurs as a column. Conversely each nonzero column has only that filling. For $n>s$ the counter forbids every nonvacuum row, leaving only the vacuum square. This proves diagonality of every canonical projector, including for ranges with no tilings at all.

Size 1 fails because the dummy is available locally. If there is no periodic tiling, size 2 works by the matching argument. If there is a periodic tiling, the recoded periodic basis configuration is annihilated by each translate for every $2\le n\le s$ on arbitrarily large tori. Each square may use its **own** virtual counter lift. At size $s+1$ the ground state is unique with gap at least one. In both cases every positive energy for every range is an integer. Thus
$$
 n_*=\begin{cases}2&\text{no periodic tiling},\\s+1&\text{periodic tiling}.\end{cases}
 \tag{4}
$$
This also precludes a general fixed-factor approximation to the promised minimum. For a two-sided factor $K\ge1$, fix $s+1>2K^2$ to separate the possible output intervals. This reduction uses exactly the patch images in the question. Discarding virtual sectors on the grounds that they are absent from the torus vector would change the problem.

## 4. The injective range reduction

Suppose $\Gamma$ is injective on an $r\times r$ square. Set $p=r+1$. We use the standard fact that unions of injective regions are injective ([Molnár et al., Lemma 4](https://arxiv.org/abs/1804.04964)). Hence all rectangles of both dimensions at least $r$ are injective by covering them with translates. We recall the intersection argument to make the range comparison explicit.

For adjacent slabs $X,Y,Z$ in this order, with no $X$–$Z$ edges and $Y$ injective,
$$
 (G_{XY}\otimes\mathcal H_Z)\cap(\mathcal H_X\otimes G_{YZ})=G_{XYZ}.
 \tag{5}
$$
Both spaces restrict $Y$ to $G_Y$. Apply its inverse to expose the boundary legs. On the left, membership in the first space only constrains $X$ together with the exposed $Y$ legs facing $X$. All other $Y$ legs are free. The second space similarly constrains $Z$ and the opposite legs. The two constraints are on disjoint factors. Their intersection imposes both with the remaining legs free. Reapplying $\Gamma_Y$ gives exactly the columns for $XYZ$, including their linear span.

On every open rectangle with sides at least $p$, the common kernel of its internal $p$-squares equals its boundary image. First grow a strip of height $p$ one column at a time, overlapping the last $p$-square in $r$ columns. Then grow by one row, overlapping a strip of height $p$ in $r$ rows. Equation (5) applies at every step. The reverse inclusion follows from nesting.

For $m\ge p$ let $\mu_m>0$ be the least positive eigenvalue of the sum on an open $m$-square, taking 1 if the complement is zero. The open-patch statement and translation counting give
$$
 H_p\le H_m\le \frac{(m-p+1)^2}{\mu_m} H_p.
 \tag{6}
$$
Indeed the open sum on each $m$-square dominates $\mu_m h_{m}$ there, and each $p$-square occurs $(m-p+1)^2$ times. These constants may depend on $m$ but not on $L$. Together with monotonicity for $m<p$, (6) shows that **some size works if and only if $p$ works**. When it does, (2) can be stopped after $r$ summands.

## 5. What is required in addition to injectivity?

Here is an equivalent condition involving only virtual pairs and finite block Gram matrices, keeping the nonuniform metric. Choose any fixed $\ell\ge r$. Tile each torus axis by intervals of lengths from $\ell$ to $2\ell-1$, using length $\ell$ except for a possible remainder added to the last. Work at large enough $L$ to have at least four intervals per axis. Let $B$ run over the product blocks of this grid and $e$ over nearest-neighbour block edges. Define
$$
 M=\bigotimes_B(\Gamma_B^*\Gamma_B),\qquad
 \Omega=\bigotimes_e \Omega_e,\qquad
 \Omega_e=\bigotimes_{\text{bonds across }e}\sum_i |i,i\rangle.
$$
Use the $M$-metric $\|x\|_M^2=x^*Mx$ on all exposed half-edges and let $S_e$ be the space with the $e$ factor fixed to $\Omega_e$ and all other factors free.

**Exact additional condition.** A constant $C>0$ independent of the large torus must exist such that for every virtual vector $x$
$$
 \min_{z\in\mathbb C}\|x-z\Omega\|_M^2
 \le C\sum_e\min_{y\in S_e}\|x-y\|_M^2 .
 \tag{7}
$$
This can be tested analytically with any one fixed $\ell\ge r$. The statement is equivalent for all such fixed choices. It does not require the physical Hamiltonian or a blocking scale that grows with $L$.

**Proof.** Put $K=\sum_e h_{B\cup B'}$ over adjacent blocks $B,B'$. Each term commutes with every block projector $P_B$, since an incident pair image is contained in the one-block image. On the orthogonal complement of the all-good block space, $K\ge I$ by resolving the commuting block projectors and taking any edge incident to a bad block. On the all-good space $\bigotimes_B\Gamma_B$ is an isometry from the $M$-metric. It sends $S_e$ exactly onto the good states satisfying the pair constraint. The intersection of the $S_e$ is the line through $\Omega$ because the pairs are disjoint in virtual coordinates. Thus the torus PEPS is nonzero, the kernel of $K$ is exactly its line, and (7) is equivalent to a uniform gap of $K$.

Here are explicit comparisons. Put $m=4\ell-2$. Each pair fits inside an $m$-square anchored at its first corner, with at most two pairs per corner by using the right and down neighbours. Thus $K\le2H_m$. Conversely for $\ell\ge p$ let $\mu$ be the minimum of the positive open $p$-square gaps on the finite list of pair rectangles, again using 1 for an empty complement. The rectangle argument in Section 4 gives $K\le(4/\mu)H_p$, since any included $p$-square has its first site in a block with just four incident pairs.

For the reverse comparison, a $p$-square meets at most two intervals in either direction even for $\ell=r$. Enclose it in the $2\times2$ cluster of blocks starting with the block of its first site. On each such cluster the sum of its four internal pair terms has kernel the cluster image. Indeed the same inverse-block argument fixes all internal virtual pairs and leaves the outer legs free. Write $\nu>0$ for the minimum of the resulting finite list of positive cluster gaps, using the same convention. The sum on this cluster dominates $\nu$ times the original $p$-term. Each pair belongs to two clusters and there are at most $(2\ell-1)^2$ first sites per starting block. Hence
$$
 H_p\le 2(2\ell-1)^2 K/\nu .
$$
At $\ell=r$ one may use $K\le 2H_m$ and (6) for the other direction. These comparisons prove uniqueness at $p$ and necessity and sufficiency of (7) for existence. In particular (7) certifies a gap at $p$ of at least $\mu_m\min(1,1/C)/(2(m-p+1)^2)$.

## 6. A finite sufficient test

Fix $\ell\ge r$ as above. On each possible union of two incident block pairs let $P_e,P_f$ be the two good-pair projections, with identities on the unused blocks. Compute
$$
 \alpha_{ef}=\|P_eP_f-P_{\operatorname{ran}P_e\cap\operatorname{ran}P_f}\|.
$$
Take $\alpha$ to be the maximum sum of these six numbers about an edge over the finitely many allowed local interval lengths and orientations. One can include every combination allowed by a rectangular grid, even those absent from the chosen tiling. **If $\alpha<1$, size $p$ works**, with gap at least
$$
 \frac{\mu_m(1-\alpha)}{2(m-p+1)^2}.
 \tag{8}
$$
The angle test uses only individual pairs and incident triples. The constant in (8) also uses one finite open square. When $\ell\ge p$ the alternative bound $\mu(1-\alpha)/4$ avoids that larger square.

To prove this put $q_e=I-P_e$. On the complement of the common good space the sum $P_e+P_f$ has norm at most $1+\alpha_{ef}$: the two restricted ranges have inner products bounded by $\alpha_{ef}$ on unit vectors, so the map adding the two range vectors has squared norm at most $1+\alpha_{ef}$. Hence $(q_e+q_f)^2\ge(1-\alpha_{ef})(q_e+q_f)$. Equivalently their anticommutator is bounded below by $-\alpha_{ef}(q_e+q_f)$. Disjoint pairs commute with nonnegative product. Summing gives $K^2\ge(1-\alpha)K$. Use the comparisons above.

**Known gapped family, used as an illustration.** Take $r=\ell=1$ and equal virtual dimension $D_0>1$. Let $A_0$ send each virtual tuple to its own orthogonal physical symbol with positive weight factorized over its four legs. Take
$$
 A=(I+E)A_0,\qquad \|E\|\le 1/64.
$$
Every such tensor has **minimum two and gap greater than $1/20$ at size two**. The perturbation may couple all four registers. At $A_0$ the two good-pair projections commute: restrict to the common good on-site spaces, where each acts only on its own facing pair of half-edges. Outside, a bad on-site space kills every incident good-pair projection and reduces all the others. Thus $P_eP_f=P_{e\cap f}$ at reference, where the last symbol denotes projection onto the intersection.

On a triple of blocks the two ranges and their intersection are each transformed by the same invertible $T=(I+E)^{\otimes 3}$. This includes spectator spaces because the map is onto on the spectator. With $\delta=(65/64)^3-1=12481/262144$ we have $\|T-I\|\le\delta$. For a subspace and its image the two directed distances of unit vectors to the other space are bounded by $\delta$ and $\delta/(1-\delta)$, by using $T$ and $T^{-1}$. The larger bounds the difference of orthogonal projections in norm: in $P-Q=P(I-Q)-(I-P)Q$ the two outputs are orthogonal and the inputs split orthogonally along $Q$. Thus $\alpha_{ef}\le3\delta/(1-\delta)$ by subtracting the reference product and the reference intersection. In (8) we have $m=p=2$, $\mu_m=1$, and obtain
$$
 \gamma\ge\tfrac12(1-18\delta/(1-\delta))=25005/499326>1/20.
$$
Size one fails since its image has dimension $D_0^4>1$. The gap of the example in Section 6 is already covered by [Schuch, Pérez-García and Cirac, Section III.2 and Appendix E](https://arxiv.org/abs/1010.3732). It is included only to illustrate the test.

For clarity, the reference square projectors commute because they test the on-site spaces and the fixed internal edge pairs on separate registers. In the polar decomposition of $I+E$ the unitary can be dropped by conjugation. Normalize the positive part to norm one. Its eigenvalue ratio is at least $63/65$. With $\mu=(65/63)^2$, Appendix E, equation (E2) and the square-lattice average give the deformed-Hamiltonian gap bound $g=1+4\mu^2(1+\mu-2\mu^2)$ at this worst ratio. The expression decreases for $\mu\ge1$. Each deformed term has the required kernel and norm at most $\mu^4$ by the four inverse factors on each side. Comparing to the orthogonal projector onto the complement of that kernel gives a projector gap at least $g/\mu^4>0.066$. Thus our angle calculation does not improve the known gap.

## 7. Scope relative to the sources

[Cirac, Garre-Rubio and Pérez-García, Question 1](https://arxiv.org/abs/1903.09439) records the $r+1$ uniqueness result just after Definition 4. We use that scale and compare the **gaps** of all larger fixed ranges to it. See also [Pérez-García et al.](https://arxiv.org/abs/0707.2260) on uniqueness, [Jia and Capel](https://arxiv.org/abs/2301.08241) on generic injectivity, and [Schuch et al.](https://arxiv.org/abs/1010.3732) on gapped phases and projector comparisons. The sweep inequalities and projection-angle method are established tools. [Scarpa et al., Supplemental Material II](https://arxiv.org/abs/1802.08214) already prove undecidability for an open-boundary parent-gap problem and use a tile sector. The periodic minimum reduction here concerns exact canonical square images, including the promise that **every** input has a working range and that all torus vectors are the same vacuum. The obstruction there is in uniqueness even with commuting terms and a separated positive spectrum.

Compare the sufficient boundary factorization method of [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691), applications to AKLT models by [Pomata and Wei](https://arxiv.org/abs/1911.01410), [Kastoryano](https://arxiv.org/abs/2609.27993) and the [square lattice report](https://hexagonmath.org/pdf/2611.00580v1), and [the edge-model manuscript](https://raw.githubusercontent.com/d3741141-arch/m7-peps-gap-bounds/76ce65d692310e4f84e369baed511174b8ff6e61/paper/manuscript.pdf). No result from the recent reports is required. Earlier submissions [#4806](https://github.com/OpenRSI-Foundation/physics-commons/issues/4806) and [#6574](https://github.com/OpenRSI-Foundation/physics-commons/issues/6574) concern boundary estimates. [#8543](https://github.com/OpenRSI-Foundation/physics-commons/issues/8543) treats boundary locality and [#8544](https://github.com/OpenRSI-Foundation/physics-commons/issues/8544) treats equality of torus vectors. The latter alone cannot distinguish the parents in (4).

The general formula tests an infinite sequence. It gives no stopping rule for negative inputs, and (4) prevents even an always-terminating minimum algorithm on promised positive inputs. For normal tensors (7) is exact and (8) is a finite sufficient criterion. Failure of (8) alone settles nothing. No undecidability claim is made on normal tensors.
