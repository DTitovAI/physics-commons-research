# Vacant paths on a Poisson street grid with unbounded radii

Denis Titov · [PC-91699](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91699) · proposed full solution

**Theorem.** In the model of [Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17957),
for every $0<\lambda\le 10^{-1300}$ the complement of the open disks has an unbounded connected component with positive probability. In particular $\lambda_{\rm vac}>0$. The constant is deliberately small. The argument also gives positivity for any nonnegative independent identically distributed radii having a finite positive exponential moment.

The open question in [Hilário, Sá, Sanchis and Teixeira](https://doi.org/10.1007/s00440-026-01470-4), §9, p. 494, concerns a vacant phase on axis-parallel Poisson streets, specifically mentioning exponential radii. Here we prove the low-density assertion. The large-density comparison is already in the question. The fixed-radius setting and a related comparison with stretched grids appear in [Jahnel, Jhawar and Vu](https://arxiv.org/abs/2205.15366), §§2–3.

There are two costs of a crowded strip. We retire some parallel grid lines near it, and we pay for crossing it in the transverse direction. We will bound these costs by **independent** random variables. A disk reaching beyond the retired lines is handled by cutting the lattice around it, at cost linear in the radius. Filling the entire square with defects would require a quadratic cost.

## 1. Two inputs

**Stretched grid.** By [Hilário et al.](https://doi.org/10.1007/s00440-026-01470-4), Theorem 1.1 and §2, take independent sequences of independent positive geometric weights in the two directions, each weight satisfying
$\Pr(W>m)=\rho^m$ for integers $m\ge0$. Conditional on these sequences keep the bonds of $\mathbb Z^2$ independently, with probability $p^{W^x_i}$ from $(i,j)$ to $(i+1,j)$ and $p^{W^y_j}$ from $(i,j)$ to $(i,j+1)$. There is positive probability of percolation if
$$
\rho\le 10^{-96},\qquad p^4\ge 1-10^{-60}.
\tag{1}
$$
This uses their $L=10^6$ and counts the final step in each gap. Equivalently one conditions on retained grid lines at the origin and contracts the straight runs between consecutive retained lines. The origin convention causes no size bias with this conditioning. Even starting with the unconditioned line-deletion version, conditioning on the two lines present can only increase the connection probability.

**Union of independent defects.** Use [Spinka, Lemma 2.1](https://arxiv.org/abs/2506.04797). Independently activate deterministic finite sets $D_t$ in a countable ground set with probabilities $b_t$. Their union is dominated by independent defects of common probability $d$ provided that, for some $0<\varepsilon<1$,
$$
 \varepsilon+\sup_v\sum_{t:v\in D_t} b_t\,\varepsilon^{-|D_t|}\le d\le1 .
\tag{2}
$$
This is a relaxed bound. Repetitions of sets are allowed. To see it directly, add independent defects of probability $\varepsilon$ on the ground set. Conditional on any finite observation of the enlarged union away from $v$, activation of $D_t\ni v$ has posterior probability at most $b_t\varepsilon^{-|D_t|}$. Indeed an observed zero in the set rules out activation. Otherwise the observations outside the set are independent of its activation and the observed ones inside could all be supplied by the added defects with probability at least $\varepsilon^{|D_t|}$ independently of those outside observations. The added defect at $v$ is still independent. A union bound and sequential coupling with independent uniforms prove (2). One may sample the underlying variables conditionally on the enlarged union to retain their joint law. This proof applies for each fixed environment, with a constant dominating law whenever the bound is uniform.

## 2. Independent costs on the two axes

Use a square lattice of physical mesh $B=10^4$ and write coordinates in mesh units. Ignore the null event of a street lying on a grid line. The vertical street count $N_i$ in $[i,i+1)$ is Poisson with mean $B$. These counts are independent, and the horizontal counts have an independent copy of this law. Put
$$
 M=10^6,\qquad u=10^{-600},\qquad r=10^{-100}.
$$
On the first axis take mutually independent flags $Z_{ik}$, $i\in\mathbb Z$, $k\ge1$, with probabilities $u^k$. There are almost surely only finitely many flags equal to one at each $i$, by summability. Set $A_i=\max(\{0\}\cup\{k:Z_{ik}=1\})$. Separately sample an independent sequence of $H_i$ with $\Pr(H_i\ge k)=u^k$ for $k\ge0$. We can couple the street counts so that
$$
 \lfloor N_i/M\rfloor\le\min(A_i,H_i).
\tag{3}
$$
Indeed for $k\ge1$,
$$
 \Pr(N_i\ge Mk)\le \exp(B(e-1)-Mk)\le u^{2k}
 \le \Pr(A_i\ge k,\ H_i\ge k).
$$
The middle inequality follows already from $e<3$ and $\log 10<3$. Couple in each strip by quantiles, randomizing uniformly within the probability interval of the minimum. Given the count, put the streets at independent uniform positions. This preserves the Poisson law. Repeat independently on the second axis.

Each flag $Z_{ik}=1$ retires all vertical grid lines with integer indices in $[i-k,i+1+k]$. We can retire additional lines to make the retirement indicators independent Bernoulli variables of parameter $r$. Indeed in (2), with $\varepsilon_0=10^{-101}$ the sum at a line is at most
$$
 \sum_{k\ge1}(2k+2)u^k\varepsilon_0^{-(2k+2)}
 <10^{-194}.
\tag{4}
$$
The first term is $4\cdot 10^{-196}$ and the ratio of successive terms is at most $2\cdot10^{-398}$, so adding $\varepsilon_0$ still gives less than $r$. Apply the same construction independently on the horizontal axis. These additional retirements use only the flags and fresh randomness. Thus the final retirement indicators are independent of both sequences of $H$'s, although they can be dependent on the actual street counts.

The working graph has vertices at intersections of retained lines and a bond for each **whole** straight segment between consecutive such intersections on a retained line. We call the original mesh bonds unit bonds. A working bond is usable only if all its unit bonds pass the tests below.
## 3. Encoding all the disks

Now fix the entire environment so far, including the auxiliary variables on both axes and the street locations. Generate the independent marked center processes conditional on this environment as in the question. For a center in cell $(i,j)$ (lower left corner), set $k=1+\lfloor R/B\rfloor$. Its disk is contained in
$$
 D_{ijk}=[i-k,i+1+k]\times[j-k,j+1+k].
$$
On each vertical street the count of centers in that cell and bin has mean at most $\lambda B e^{-B(k-1)}$. Counts are independent across disjoint cells, distinct streets and different bins, by Poisson splitting. The same holds on horizontal streets. We specify defects for vertical sources and use the transposed rule for horizontal sources.

**Strip case, $k\le A_i$.** All vertical grid lines crossing the square are retired, by the flag at $A_i$. Group the $N_i$ streets in the strip into $H_i+1$ layers of at most $M$ streets each, allowing empty layers, by (3). For each layer containing a center of this cell and bin, mark the $2k+2$ horizontal unit bonds below as defective in this layer.
$$
 [(i,h),(i+1,h)],\qquad h=j-k,\ldots,j+1+k .
$$
A working vertical bond cannot meet the disk. Any working horizontal bond meeting it must span the whole horizontal projection of the square, since its endpoints lie on retained vertical lines. Hence that bond contains one of the marked unit bonds. This argument is why only entire working bonds are used.

**Cut case, $k>A_i$.** By (3) there are fewer than $Mk$ streets in the strip. If a vertical source of this cell and bin is present, mark all unit bonds from a lattice vertex in the closed square $D_{ijk}$ to a vertex outside the square. These $8k+8$ bonds form a cut. All such cuts, including those from horizontal sources, are in one common family.

No infinite component of usable working bonds can meet a disk of the cut case. A unit bond meeting its disk has a vertex in the square, since the square is aligned with integer coordinates. Starting from such a vertex along the subdivided infinite component, a path to the exterior must use a cut bond. The same argument applies to a working vertex in the disk. In particular this rule need not keep finite components outside the disks.

## 4. Independent product bounds conditional on the environment

For the strip case use as ground elements the unit bonds with their layer index, using $H_i^x+1$ layers for horizontal unit bonds at abscissa $i$ and $H_j^y+1$ for vertical ones at ordinate $j$. For the cut case use the ordinary unit bonds. The two families use disjoint Poisson restrictions fixed by the environment, so apply (2) to the two families independently. In particular, membership in one case or the other is decided by the bin and the environment before revealing occupied bins. Distinct indices within a family also use disjoint restrictions, even when their marked bond sets overlap.

At a specified layered bond there are at most $2k+2$ possible strip sets at bin $k$, each of activation probability at most $\lambda BM e^{-B(k-1)}$. At an ordinary unit bond there are at most $2(2k+3)^2$ possible cut sets at that bin, including both source orientations. This follows by bounding the possible grid translations having either endpoint in the square and the other outside. Each has activation probability at most $\lambda BMk e^{-B(k-1)}$.

Set $\varepsilon=10^{-64}$ and $b=10^{-63}$. Both sums in (2) are bounded by
$$
 \sum_{k\ge1} 50 k^3\,\lambda BM e^{-B(k-1)}
               \varepsilon^{-16k} <10^{-262}.
\tag{5}
$$
Indeed $8k+8\le16k$, the first majorant term is at most $5\cdot10^{-265}$, and $e^{-B}<10^{-3000}$, so each successive ratio is at most $8\cdot10^{-1976}$. In particular (2) applies with $d=b$.

Consequently we can use independent failures of probability $b$ on each layered bond, and independently on each ordinary bond, covering all marked defects. These are conditional product laws, with the same failure probability for every fixed environment. A horizontal unit bond in strip $i$ is available after this comparison with probability
$(1-b)^{H_i^x+2}$, independently across unit bonds. Vertical bonds have the analogous exponent with $H_j^y$. Put $p=(1-b)^2$. Thinning once more independently, use exactly $p^{1+H_i^x}$ and $p^{1+H_j^y}$, respectively. This is possible since $H+2\le 2(1+H)$.

## 5. Distribution after contraction

Condition on both grid lines through the origin being retained, an event of probability $(1-r)^2$. Along each axis successive positive gap lengths $G$ in either direction are independent with $\Pr(G>m)=r^m$. By the construction in §2 they are independent of all $H$ variables. For a gap from $a$ to $a+G$, the exponent on a working bond is
$$
 W=\sum_{i=a}^{a+G-1}(1+H_i).
$$
Given the retained lines, distinct gaps along an axis use disjoint sequences of independent weights. The two axes are independent. For a single gap, the generating function is
$$
 \mathbb E z^W=\frac{(1-r)f(z)}{1-r f(z)},\qquad
 f(z)=\frac{(1-u)z}{1-uz}.
$$
Thus the $W$'s are independent across gaps, with $\Pr(W>m)=(r+u-ru)^m$. Parallel working bonds spanning the **same** gap share this weight. Given the whole environment, different working bonds use disjoint unit bonds and have independent states with probabilities $p^W$. Since these probabilities depend only on the gap weights, the product law also holds conditional on just the weights.

We have exactly the stretched model in (1), with $\rho=r+u-ru<10^{-96}$ and $p^4=(1-b)^8\ge1-8b>1-10^{-60}$. With positive conditional probability there is an infinite connected component. It is unbounded in the plane since the mesh is positive. Every point of its realization by straight segments is vacant by §3. The conditioning event has positive probability, so the unconditional vacant percolation probability is positive as claimed.

## 6. Other radius laws

If $\Pr(R\ge t)\le C e^{-ct}$ for constants $C\ge1,c>0$, first enlarge $B$ so $cB\ge10^4$. Choose an integer $M$ with $M\ge 2B+4000$ so that (3) still follows from the exponential Markov bound. Keep $u,r,\varepsilon_0,\varepsilon,b$ fixed and take $\lambda>0$ small enough that $\lambda BMC\le10^{-1290}$. The proof of (5) now uses $e^{-cB}$ and the extra factor $C$. All other comparisons remain valid, including at atoms of the radius law by the half-open bin convention. A finite positive exponential moment gives such a bound by Markov's inequality.

The [rational checks](check.py) verify the numerical budgets, the geometric convolution and finite instances of the two geometric rules. The infinite-volume conclusion follows from the proof and (1).
