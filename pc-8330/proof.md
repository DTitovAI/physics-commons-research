# Certifying a spectral form factor when even the visible gap graph has no triangle

Denis Titov · [PC-8330](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8330) · partial result

**Result.** One short, noisy local squared-commutator record can certify 15 pair differences with only eight visible positive frequencies in the decoded signal. No hidden frequency, pair label, nonzero minimum level spacing or generic-position assumption is supplied to the certificate. Just **seven** of those values suffice in the unlabeled witness model, and every choice of six fails in this example. The new ingredient is forced connectivity followed by finite completion on a grid. The actual energies may be arbitrary real numbers. The test is sufficient. Its quantitative raw precision in the examples is extreme.

## 1. Completing real levels from some unlabeled intervals

Let $D$ levels counted with multiplicity have width at most $W$ in chosen units. A witness $a$ promises just one pair whose absolute difference lies within $\delta$ of $a$. Suppose the witnesses are distinct positive integers, with $(2D-1)\delta<1$. Assign each witness to any realizing pair. These edges form a simple graph, since intervals are disjoint.

**Completion lemma.** Suppose every possible assignment is connected. Form the list of nondecreasing integer $D$-tuples starting with zero and ending at most at $\lfloor W+(D-1)\delta\rfloor$, whose differences include all witnesses. For some tuple on the list, all true ordered-by-level pair differences are within $(D-1)\delta$ of their integer counterparts. If all listed tuples have the same difference multiset, one obtains the same bound on the sorted difference list. With several possible lists, take the union of the resulting enclosures. The unit can be scaled freely.

*Proof.* Translate the least level to zero. On a spanning tree propagate signed integer edge labels from that vertex in the order dictated by the actual endpoints. The resulting integers are within $(D-1)\delta<1/2$ of the levels, so they are their nearest integers in nondecreasing order, even with ties. On any additional witness edge the rounded signed difference is within $(2D-1)\delta<1$ of its signed label and hence agrees exactly. On the tree path between **any** two vertices the errors sum to at most $(D-1)\delta$. Sorting preserves this maximum error. This argument introduces no lattice assumption on the true spectrum. ∎

For example, if no two distinct labels sum to a third, there is no triangle, because a triangle on the line gives an exact sum and $3\delta<1$. A disconnected triangle-free graph on $D$ vertices has at most $\lfloor(D-1)^2/4\rfloor$ edges. Indeed on a component with $v$ vertices and $e$ edges, adjacent degrees sum to at most $v$, so $4e^2/v\le\sum d_i^2\le ve$. Sum the resulting integer bounds, maximized by a split $D-1,1$ (the successive differences of $\lfloor v^2/4\rfloor$ are nondecreasing). This proves the connectivity hypothesis whenever the count exceeds this bound. Other ways of proving forced connectivity suffice too.

**Six-level certificate.** Take $D=6$, $W=72$, $\delta=1/100$ and only

$$
 A=\{9,12,28,32,67,70,71\}.
$$

There is no sum triangle and $7>6$. The last rounded level is 71 or 72. The finite part of the proof in [check.py](check.py), function grid, visits every choice of four intermediate levels with repetitions for each endpoint. There are $\binom{75}{4}+\binom{76}{4}=2498425$ choices. For each, OR one distinct bit per required label across all fifteen differences, ignoring all other differences. Mask 127 occurs exactly at

$$
 (0,1,4,13,32,71),\qquad (0,39,58,67,70,71).
$$

They are reflections. Hence each of

$$
 1,3,4,9,12,13,19,28,31,32,39,58,67,70,71
$$

occurs with error at most $0.05$. This also proves simplicity a posteriori. In particular 13 and 58 are separated from zero even if several other lines cannot be resolved. The compatible-triangle rank here is zero. The earlier sufficient triangle test in [#17939](https://github.com/OpenRSI-Foundation/physics-commons/issues/17939) needed at least 13 witnesses in this dimension and rank 8 for 13. Its worst-case ambiguity with 12 visible lines still stands. The advance is for a different, verifiable condition. The number of visible lines does not by itself decide whether a given instance is identifiable.

**Sharpness for this spectrum.** Even if the measured labels are exact, **every** subset of six out of these 15 distinct differences fits another spectrum of width at most 72 with a different pair multiset. The second finite proof, function lower, computes 15-bit incidence masks on integer configurations with endpoints 70, 71 or 72. Discard the full mask, since the original differences are distinct. For each of the $\binom{15}{6}=5005$ queries select a superset mask, and independently recompute the actual 15 differences of its stored competitor, checking both inclusion and disagreement. All queries succeed. There is no need to exhaust all rivals for this direction. Consequently seven is the **minimum sufficient number for a well-chosen subset here**, given just the dimension, bandwidth and unlabeled distance witnesses with no information on other lines. This is not a lower bound on raw time samples or an ambiguity assertion for full quantum records. In particular it does not require the competitors to have the same amplitudes.

## 2. Witnesses from signed data

Work in the full six-dimensional sector, maximally mixed there. Take a sector rank-one local projection $P=|p\rangle\langle p|$, another local projection $Q$, $PQ=0$, and a common real basis for $H,P,Q$. For normalized $p$ in a real energy basis, direct expansion gives

$$
 C(t)=\tfrac13 s(t)(1-s(t)),\quad s(t)=\langle e^{itH}p,Qe^{itH}p\rangle
 =s_0+\sum_{i<j}2p_i p_j Q_{ij}\cos(tg_{ij}),\quad g_{ij}=|E_i-E_j|.
$$

The raw signal may contain sums of gaps. The eight-line statement concerns $s$. Centering $H$ gives $s(t)\le(W|t|/2)^2$. On our grids $t=i h$, $h=1/5000$, $1\le i\le47$ or $57$, this is below $1/4$. Decode by the smaller root. If the recorded $C$ has absolute uncertainty $\eta$ and its upper endpoint is below $1/16$, clipping at zero if needed, the derivative $3/\sqrt{1-12C}$ is at most 6. The decoded error is at most $6\eta$.

Here is the signed witness argument of #17939 in a monomial implementation, with a direct way to design a filter for a selected subset. About the sample midpoint $t_*$, average the two decoded values at offsets $\pm jh$ to obtain $D_j$. These are Chebyshev moments of signed atoms at $x=\cos(hg)$ with weights $2p_i p_jQ_{ij}\cos(t_*g)$ plus a constant atom at 1. For $j=0$ use the central value. Form

$$
 u_j=2^{-j}\sum_{k=0}^j\binom jk D_{|j-2k|},\qquad
 M_j=u_j-u_{j+1}.
$$

The cosine power identity makes $M_j$ the monomial moments of the same measure multiplied by $1-x$. The constant disappears. There are at most $N=15$ remaining nodes, and each recorded moment has error at most $12\eta$.

For a proposed center $y$ and polynomial $p_0(x)=\sum_{\ell<d}c_\ell x^\ell$, put $v_j=\sum_\ell c_\ell\widehat M_{j+\ell}$, $a=v_0$, $b=\max_{0\le j\le N}|v_j-ay^j|$. Use the strict test

$$
 |a|r^N>2^N(b+12\eta\sum |c_\ell|),\qquad 0<r<1.
$$

Indeed the monic polynomial $R$ with the true distinct nodes as simple roots has degree at most $N$ and coefficient sum in absolute value at most $2^N$. Its true weighted moment against $p_0$ vanishes, so $|aR(y)|$ is bounded above by the right side. Without a node within $r$, it would be at least the left side. This covers arbitrary cancellations, unknown extra lines, and coefficients chosen from the same noisy data. The empty product convention handles empty support.

For each of the seven labels $g_0$ use $y$ approximating $\cos(hg_0)$ to $10^{-10}$ or better, $r=10^{-9}$. On either intervening interval of length $0.01$ the absolute derivative of $\cos(hg)$ is at least $8h^2/2$ by $\sin z\ge z/2$ for $0\le z\le1$. The resulting change exceeds $r+10^{-10}$. Monotonicity on the entire band proves the claimed gap interval.

**Selecting the filters.** Use $2(N+d)+1$ samples. Solve $v_j=y^j$ for $0\le j<d$ with a common nonzero scaling of the right side allowed. Try $d$ up to the available order, skipping singular systems. The linear solve proposes a polynomial. Only the displayed residual test decides. This uses neither the other six centers of the older example nor an assumption that $d$ equals the true number of nodes. The test takes the seven proposed centers as hypotheses to certify. In a search one may scan all integers from 1 to 72 without changing the bounds.

## 3. Exact reproducibility and local realization

Use the one-excitation sector of six spins. In the energy basis take $E=(0,1,4,13,32,71)$ and set

$$
 O=\tfrac1{25}\begin{pmatrix}0&15&20\\15&-16&12\\20&12&-9\end{pmatrix},
 \quad Q=\tfrac12\begin{pmatrix}I&O\\O^T&I\end{pmatrix},
 \quad p\propto(-O{\bf1},{\bf1}).
$$

Orthogonality of $O$ gives a rank-three projection annihilating $p$. Every component of $p$ is nonzero. Precisely eight off-diagonal upper entries of $Q$ survive, giving exactly $A\cup\{31\}$. The certificate ignores 31. Choose site 1 to be $p$, sites 2–4 an orthonormal basis of the image of $Q$, then complete the basis. Occupation at site 1 and the projection onto nonzero excitation on sites 2–4 restrict to $P,Q$. The transformed real symmetric $H$ is implemented by on-site energies and two-site excitation hopping with that matrix on this finite chain. There is no imposed translation invariance or thermodynamic limit.

For comparison use the same energies and the earlier #17939 geometry with $p\propto(2,1,1,1,1,1)$ and $Q$ projecting onto the orthogonal rows $(0,1,1,-3,1,0),(1,1,1,0,-2,-2)$. This pair has 13 visible lines. Both cases have signed coefficients. The [output](check.txt) verifies all seven tests using 47 samples at $d=8$ and 57 at $d=13$ respectively, with $\eta=10^{-245}$ in raw units. The data generator is separate from the certifier. The latter gets readings, $d$, bandwidth and proposed labels. The grid enumeration uses only the certified labels and prior bounds.

Details for independently checking the finite proof. Let $B=10^{410}$. The cosine routine uses 160 Taylor terms at arguments of magnitude at most 1. After scaling by $B$ the remainder is below one unit since $320!>B$. Each integer recurrence truncation costs less than one more unit and earlier errors contract by a factor at most $1/2$ per step. Total error is below 320 units. Since $s(0)=0$, compute $s$ from cosines minus one. The sum of absolute weights is checked to be at most three. Flooring once costs at most one further unit, hence the error in $s$ is below $961/B$, also sufficient for the raw $s(1-s)/3$ tolerance. Samples are stored as integers in units $1/(3B^2)$, inverted by exact square root. Moments share a common scale $2B\,2^{N+d}$. Elimination uses checked integer divisions, back substitution and the final inequalities use rationals. For each passing record the conclusion holds for **every** compatible true signal inside the stated raw box. No claim of realistic laboratory precision is made.

## 4. Spectral decision and scope

For a preassigned smoothing probability $\mu$ with finite first absolute moment and a supplied smooth-density subtraction $L$, compare

$$
 K=\big(6+2\sum_{i<j}\int\cos(tg_{ij})\,d\mu(t)-L\big)/6
$$

with the matching random-matrix band in the same units. Using the 15 integer differences incurs error at most $25\delta\int |t|\,d\mu(t)$ by Lipschitz continuity (or use $\delta$ for the seven directly witnessed gaps). Add any calibrated subtraction uncertainty divided by six. For a uniform interval of length $T$, the **total absolute contribution** of the previously hidden 13 and 58 to this normalized statistic is at most $2[(13-5\delta)^{-1}+(58-5\delta)^{-1}]/(3T)$ by direct integration. This bound comes from the measured witnesses. Smoothing alone supplies no lower bound on an unobserved splitting.

An enclosure wholly inside or disjoint from the specified band certifies that comparison. Otherwise abstain. Use this early-time interpretation only if the chosen grid is inside the independently specified usable window. The finite examples demonstrate inference from short-time signals and do not establish a transient or a chaotic phase. Growth near an unstable saddle cannot force the verdict merely by looking exponential. No exponential window is required in chaotic systems either. Recovery of one statistic under these conditions is far from a general criterion for many-body chaos.

**Attribution.** The projection calibration builds on Qingyun Qian [#3022](https://github.com/OpenRSI-Foundation/physics-commons/issues/3022). See also my [#5672](https://github.com/OpenRSI-Foundation/physics-commons/issues/5672) on increments, Feng-Yuan Kuang [#13849](https://github.com/OpenRSI-Foundation/physics-commons/issues/13849) on ladder contrast, and my [#17939](https://github.com/OpenRSI-Foundation/physics-commons/issues/17939) on signed witnesses and triangle reconstruction. One-dimensional unlabeled reconstruction has a substantial literature, including Connelly, Gortler and Theran, [Reconstruction in One Dimension from Unlabeled Euclidean Lengths](https://doi.org/10.1007/s00493-024-00119-x). The specific claim here is a deterministic sufficient completion certificate and its realization for signed quantum data. See also [the source review](https://doi.org/10.1103/PRXQuantum.5.010201) and [Xu, Scaffidi and Cao](https://arxiv.org/abs/1912.11063) on interpreting scrambling.
