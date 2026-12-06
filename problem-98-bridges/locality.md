# What a lower-energy state would have to look like

The [finite switching estimate](switch.md) improves the sufficient whole-box cutoff from 6600 to 510 and the sufficient slab mean from 130 to 7 triplets per layer. The estimate here gives complementary asymptotic and spatial information.

All expectations below are at $g=63/100$ and $h=9/100$. Write $K=(H-E_D)/J$ and $\mu=\langle D\rangle$. The projectors $Q_i$ onto strong-dimer triplets commute. A face is occupied when all four dimers at its corners are triplets. Let $P$ count occupied planar faces and $W$ count occupied vertical faces. There are two orientations in $W$. The lattice here is the square lattice of dimer centres stacked in the third direction.

This argument uses the [earlier planar-face inequality](../problem-98-overlap/README.md) and the [vertical-face inequality](README.md) on the same finite periodic box. Set

$$
a=1/72,\quad d=57/31250,\quad b=4/25.
$$

Then $K\succeq aD-P$ and $K\succeq dD-bW$. In particular, $\langle K\rangle<0$ requires both $\langle P\rangle>\mu/72$ and $\langle W\rangle>57\mu/5000$. We give two ways of strengthening these separate necessary conditions. The first concerns where the probabilities can occur. The second concerns what can occur in the same measurement.

## 1. Proximity on a finite box

For a planar face $f$ and a vertical face $e$ let $p_f,w_e$ denote their occupation probabilities. Define $L(f,e)$ as the minimum cyclic layer distance between their vertices, and $S(f,e)$ as the corresponding minimum graph distance on the stacked dimer lattice. Either of the following choices gives the bound below.

* Use $r(f,e)=L(f,e)$ with $R=24$.
* Use $r(f,e)=S(f,e)$ with $R=233$.

For every pure or mixed state,

$$
\langle K\rangle\ \ge\ \frac{\mu}{10000}
-\sum_{f\ {\rm planar}}\min\left(p_f,\ b\sum_{e\ {\rm vertical},\ r(f,e)\le R} w_e\right).
$$

Each distance criterion works separately. For instance, if every layer with positive probability of a planar occupied face is at least 25 layers from every vertex of every possible vertical occupied face, the energy is at least $E_D+J\mu/10000$. Both kinds of faces may occur in unlimited numbers. This bound is on probabilities in a state. It does not assert that the two nearby faces appear in a single measurement.

### Proof

For any subset $U$ of the dimer vertices, keep the reduced state there and put the complementary dimers into a product of singlets. The expectation of every planar triangle or vertical bond crossing the cut is zero in this extension. The on-site term also vanishes at any removed dimer. All retained terms agree with their original expectations. Both face inequalities therefore hold for the Hamiltonian induced on $U$, with only faces entirely contained in $U$.

Choose a set $F$ of planar faces. Take the union of their vertices as distance-zero seeds. In the layer version, include every vertex in each seeded layer. Let $n_i$ be graph distance to this set, or infinity if the set is empty. Write $m=R+1$. For a random $s$ between $0$ and $m-1$, use the vertical-face inequality inside $U_s=\{i:n_i\le s\}$ and the planar-face inequality on its complement. Every selected face is inside $U_s$. Every vertical face charged inside $U_s$ has some vertex within distance $R$ of a seed. The combined penalty is at most

$$
\sum_{f\notin F}p_f+b\sum_{f\in F}\sum_{e:\ r(f,e)\le R}w_e.
$$

This bound is allowed to count a vertical face more than once. We now bound the cost of the cut.

Write $q_j=\Pr(s=j)$, zero outside the specified range. A nearest-neighbour bond at vertex $i$ crosses the cut with probability at most $c_i=\max(q_{n_i-1},q_{n_i})$, using zero at infinity.
For a cut between layers only, assign half of every vertical bond to each endpoint. The two neighboring dimers have total spin at most two, giving a maximum cost $3h c_i Q_i/2$ by addition of angular momenta. The unequal crossing probabilities are allowed by writing the two weights as integrals of subset indicators.

For graph distance, at each central dimer include its two outgoing planar triangles at strength at most $g c_i$ and its two vertical bonds at strength at most $h c_i/2$ each. Integrate over thresholds of these four nonnegative coefficients. At each threshold the bath has total spin at most the sum of its constituent spins. A central spin one coupled to this bath has exchange bounded below by minus that sum minus one. The largest threshold is at most $g c_i$, while the integral of the sum of constituent spins is at most $(g+h)c_i$. This bounds the cost by $(2g+h)c_i Q_i$. All costs vanish for a singlet at the centre. Hence the average cost is at most $C\sum_i c_i\langle Q_i\rangle$, with $C=27/200$ for layers and $C=27/20$ for graph distance.

Choose $t=1+(a-d)/C$ and $q_j=t^j(t-1)/(t^m-1)$ for $0\le j<m$. At distance $n<m$ the coefficient left on $Q_i$ is at least

$$
d+(a-d)\sum_{j<n}q_j-Cq_n=d-Cq_0.
$$

At distance $m$ it is at least $a-Cq_{m-1}$, which is larger. Beyond $m$ it is $a$. In both versions $d-Cq_0>1/10000$, checked in [rational arithmetic](locality.py). Minimizing the penalty independently over the choice of each $f\in F$ proves the assertion.

## 2. Both types of faces in one occupation measurement

For every finite box and every state,

$$
\langle K\rangle
\ \ge\ d\mu-\langle \min(P,bW)\rangle-\frac{16}{25}\mu^{1/3}.
$$

The minimum now acts on the simultaneous eigenvalues of the commuting face counts. In particular, if $\mu\ge 6600$, a state with energy strictly below $E_D$ must give positive probability to a pattern with **both** types of faces. More quantitatively, along any sequence below $E_D$ with diverging $\mu$, the lower limit of $\langle\min(P,bW)\rangle/\mu$ is at least $57/31250$. The box need not have any fixed aspect ratio or positive lower bound on triplet density.

### Proof

It suffices to use a purification, tensoring all operators with identity on the reference space. Put $X=(a-d)D-P+bW$, the difference between the two estimates. Fix $L>0$. Define the angle $\theta(x)$ to be zero for $x\ge L$, $\pi/2$ for $x\le-L$ and linear in between. Apply the planar estimate to $\cos(\theta(X))\psi$ and the vertical one to $\sin(\theta(X))\psi$. Their squared norms sum to one. On each pattern this gives the larger of the two estimates up to a loss at most

$$
L\max_{0\le u\le 1} u\sin^2(\pi(1-u)/4)
\ \le\ \pi^2 L/108,
$$

since $u(1-u)^2\le 4/27$. The larger estimate is at least $dD-\min(P,bW)$.

The sum of the two localized energies differs from the physical energy only in matrix elements between different patterns. Each such part of a single directed triangle changes the occupation of its tip dimer alone. When that dimer is added, the increments of $P$ and $W$ lie between $0$ and $4$, and $0$ and $8$, respectively. Thus $|\Delta X|\le4$. The new matrix element has the factor $\cos(\Delta\theta)$, with $|1-\cos(\Delta\theta)|\le\pi^2/(2L^2)$. For each fixed pattern away from the tip this is just a scalar on the off-diagonal two-sector block. The off-diagonal block of $T_i\cdot S_{j,\alpha}$ has norm $1/\sqrt2$ on the triplet sector of $i$ and vanishes on its singlet. Indeed, if $s$ projects onto the singlet of the tip, then $sS^a_{j,\alpha}(1-s)S^b_{j,\alpha}s=\delta_{ab}s/4$, and $T_i^2=2Q_i$. Summing the two outgoing triangles per dimer bounds the total absolute error by $g\pi^2\mu/(\sqrt2 L^2)$. All occupation-preserving terms pass through unchanged.

For $\mu>0$ take $L=(9/2)\mu^{1/3}$. Using $\pi^2<10$ and $1/\sqrt2<71/100$ gives a combined error coefficient below $45/108+40g(71/100)/81<16/25$. For $\mu=0$ the state is the singlet product. The cutoff follows from $(16/25)^3<6600^2 d^3$. These arguments allow coherence between occupation patterns.

## 3. Simultaneous occupation in a finite window

The previous two conclusions can also be combined, with weaker length scales and a population threshold. This gives a local statement about any family of lower-energy states of positive mean triplet density.

Use the physical integer coordinates $(x,y,z)$ of the lower-left corners of the dimer squares. Choose an axis-aligned window $U$ with a uniformly random cyclic origin and integer widths $w_x,w_y,w_z$ between one and the corresponding periods. Include a complete dimer when its anchor lies in the window. Use $P_U,W_U$ for the counts of fully contained occupied faces and $m=\mathbb E_U\langle D_U\rangle$ for the mean number of occupied dimers in the window. Write $r_i=1/w_i$ for a direction shorter than its period, and $r_i=0$ for a full period. Set

$$
\theta=\max\{1-(1-r_x)(1-r_y),r_z\}.
$$

Every state with $\langle K\rangle<0$ satisfies

$$
\mathbb E_U\langle\min(P_U,bW_U)\rangle >
(d-\theta)m-\tfrac{16}{25}m^{1/3}.
$$

For example, take widths $(2400,2400,1200)$, shortened to the full period wherever necessary. If $m\ge19500$, the left side is **greater than $m/10000$**. Both types of occupied face must then occur together inside some such window with positive probability. For any fixed positive lower bound on the mean triplet density and periods tending to infinity, a fixed window suffices. Increase the widths until its mean count reaches 19500. These conservative lengths are sufficient conditions only.

There is a more useful version for a wide stack. If $L_z\ge150$ and $\mu\ge130L_z$, some 150 consecutive layers must support both types of occupied face **in a single measurement**. If $L_z<150$ the whole-box statement of Section 2 applies whenever $\mu\ge6600$.

### Proof

Let $p=\prod_i(w_i/L_i)$. A dimer belongs to the window with probability $p$. The endpoints of a directed planar triangle have anchor displacements $(\pm1,\pm1,0)$, and a vertical pair has displacement $(0,0,\pm1)$. The probabilities that both dimers are retained are therefore $p(1-r_x)(1-r_y)$ and $p(1-r_z)$, respectively. If $\langle K\rangle<0$, then $\langle B\rangle<0$ by the vertical-star bound at $g=0$, and $\langle V\rangle<0$ by the [isolated-layer bound at $g=0.63$](../problem-98-correlations/README.md). It follows that

$$
\mathbb E_U\langle K_U\rangle
\le p[(1-\theta)\langle K\rangle+\theta\mu]\le\theta m,
$$

with strict inequality when $\theta<1$. Here $K_U$ contains only interactions with both dimers retained. Apply Section 2 to the singlet extension on each window and use concavity of the cube root. This proves the displayed necessary condition for $\theta<1$. For $\theta=1$ its right side is strictly negative. The example has $\theta\le1/1200$. For the slab version, the loss of vertical interaction is bounded above by $3h\mu/2$ times the fraction of vertical bonds cut, using the same spin-one star as in Section 1. Thus $\theta$ may be replaced by $3h/(2\cdot150)=9/10000$ in that estimate, where $m\ge150\cdot130$. The strict numerical bounds are checked by cubing positive rationals in [locality.py](locality.py).
