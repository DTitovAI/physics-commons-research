# 1. Bounded trials in a box

We give the input from the earlier constructions explicitly, including the change needed for bounded trials. See Yu [4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), [4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594), and Titov [6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476), [6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489). The two scalar sine functions below allow a uniform bound on the whole spectral mass at the same time as a lower bound on conditional variance.

Write $\|\cdot\|$ for Hilbert–Schmidt norm on matrices and $\|\cdot\|_2$ for root mean square. Constants may depend on $N$. At a dyadic scale $R_0\le R\le\sqrt b$ we need the following properties of a time-zero trial $f$.

* $|f|\le1$. In original link variables there is a finite tube $S$ such that $d_f=\mathbb E\operatorname{Var}(f\mid S^c)\ge d_*>0$. Conditioning is on all links outside $S$.
* For any translates $f_z$ with disjoint link supports and any finite linear combination $F=\sum_z a_z f_z$,
$$
                 \tfrac12\mathbb E|F(0)-F(1)|^2\le(K/R)\sum_z|a_z|^2. \tag{1}
$$
Here $F(t)$ denotes a time translate. We will only need spatial translates. The constants are independent of the number of terms.

## 1.1. Reflection and the smoothing estimate

The compact product law has direct limits along subsequences. Translation symmetry, reflections and finite-link Gibbs resampling pass to them. For resampling use continuity of the conditional integral of each continuous cylinder in finitely many exterior links, then bounded approximation. Gauge invariance and charge conjugation also pass to these limits.

In any chosen time direction use temporal gauge with the seam far outside the interval being tested. For the auxiliary gauge-fixed slices one may use all spatial matrix entries. In real and imaginary coordinates the single crossing factor is $e^{b x\cdot y}$, a positive kernel by its power series. The transfer kernel sandwiches the product by the spatial half weights. Seam integration inserts spatial gauge averaging, an orthogonal projection commuting with the transfer. These facts give site and link reflection positivity. In the link form one can delete any specified crossing factors at the near cut, since the remaining product is still positive and the far cut uses the commuting projection. For the gauge-fixed variables this argument uses the same temporal transport on both halves, with reference slice fixed and its residual spatial gauge averaged. Moving the reference within the interval leaves the law invariant by Haar averaging. This gives stationarity in the limit. See the [transfer construction](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/1-transfer.md) for the two-cut argument.

For a future function the site inner product is $\mathbb E\overline{\theta F}\,G$ with time reflected about zero. Slice norms are ordinary probability norms. The forward step is symmetric and nonnegative by reflection. Iterating $\|T^k[F]\|^2\le\|[F]\|\|T^{2k}[F]\|$ using the cylinder bound gives a contraction on the quotient. The physical closed subspace of gauge-invariant future vectors is reducing. These arguments also apply when a spatial coordinate plays the role of time.

Let $X,Y$ denote the selected spatial link entries at consecutive times. For bounded Lipschitz $G$, take $f(x)=\mathbb E_\xi G(x+\xi/\sqrt b)$ with independent standard real Gaussian coordinates. Then
$$
 \mathbb E\|f(X)-f(Y)\|^2\le
 \mathbb E_X\operatorname{Var}_\xi G(X+\xi/\sqrt b)
 \le b^{-1}\mathbb E\|\nabla G(X+\xi/\sqrt b)\|^2 . \tag{2}
$$
For the first step use the positive deleted form with density factor $e^{-bX\cdot Y}$ and Gaussian vectors
$$
 e^{\sqrt b x\cdot z-b|x|^2/2}
       \big(G(z/\sqrt b-x)-f(x)\big)
$$
in standard normal $z$. Completing the square in the scalar product at $x,y$ restores $e^{b x\cdot y}$ times the common-noise covariance minus the squared difference. Use the covariance bound $2\operatorname{Cov}\le\operatorname{Var}_x+\operatorname{Var}_y$, then stationarity. The last step of (2) is Gaussian Poincaré, obtained by weighting the squared Hermite coefficients by total degree in the gradient integral. Sum over real components. Conditional noise variances add with squared coefficients on disjoint supports, even for dependent original links. The first step also holds for linear $G$ by truncation.

## 1.2. Rectangles and paths

We recall why the rectangular defect estimate used below holds for both groups. For a rectangle of sides $m,n$ let $D(m,n)=\mathbb E\|I-U_{m,n}\|^2$. In temporal gauge this equals the squared distance in mean of two parallel length-$m$ lines at lag $n$. For a slice trial the squared lag loss is at most $n$ times its one-step loss by $1-\lambda^n\le n(1-\lambda)$. Apply (2) to a single link, then exchange axes and apply the lag estimate again. This gives $D(m,n)\le Cmn/b$. Swapping two perpendicular straight pieces of lengths $m,n$ therefore costs $C\sqrt{mn/b}$ in root mean square.

On noisy edges use $V_e=p(U_e+\xi_e/\sqrt b)$, $p(A)=2A(I+A^*A)^{-1}$, reverse by adjoint. This is an equivariant contraction in operator norm with bounded first two derivatives, by applying the sum of the two resolvents at $\pm i$ to the Hermitian dilation. It fixes unitaries. By unitary equivariance, reality at the identity and Taylor expansion, $\mathbb E_\xi V_e=\alpha U_e$ with real $|\alpha|\le1$, $1-\alpha\le C/b$. For a word of length $j$ with no repeated edge,
$$
 \mathbb E_\xi\|V(P)-U(P)\|^2\le 2N(1-\alpha^j)\le Cj/b . \tag{3}
$$
Use independence and contraction. Both this and (2) work with $2N^2$ ambient real coordinates per link, including the redundant coordinates for $SU(2)$.

Use the [path construction in 6476, sections 2.1–2.3](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/2-rectangles.md). For dyadic $s$, route labels $0\le i,j<s$ from the origin to $(2s-2,i,j)$ through stages $k=1,2,4,\ldots,s/2$. At a stage advance $2k$ steps in $x$. Before step $i\bmod k$ (numbered from zero) take $k$ steps in $y$ if the $k$ bit of $i$ is set. Before step $k+(j\bmod k)$ take $k$ steps in $z$ if the $k$ bit of $j$ is set. The starting offsets are the two residues modulo $k$. An edge determines both residues, from its coordinates or the layer of the transverse step. Its usage fraction $p_e$ is at most $k^{-2}$ and the sum of fractions per stage is at most $4k$. Thus $\sum p_e^2\le8$. Each path has $O(1+\log s)$ straight pieces with sum of square roots of lengths at most $C\sqrt s$.

For $m>4s-4$ join to a reflected reversed copy by straight parallel lanes ending at $(m-2s+2,i,j)$. Then $\sum p_e^2\le16+m/s^2$. For the average of the path words, smoothing as in (3) changes the mean by at most $Cm/b$ when $s\le m$. Its smoothed one-step squared loss is at most $C(1+m/s^2)/b$ by (2), since each derivative costs at most $C p_e$.

First take $s$ the largest power of two at most $m/4$, or one for $m<4$. Sort the full paths into a straight line and cancelling offsets. Each pair of pieces is exchanged at most once, so the swap bound gives total cost $Cm/\sqrt b$. Comparing the two slices by the smoothed trial gives $D(m,n)\le C(m^2+n)/b$. Now for $m\ge n$ use $s$ the largest power of two at most $\sqrt m/4$, or one for $m<16$. Sort the two ends separately at cost $Cs/\sqrt b$ and slide the middle across at most two rectangles of short side $h\le s$ and long side at most $m$. The previous bound in the short orientation costs $C\sqrt{(h^2+m)/b}$ per slide. For $m\le b$ the mean correction also costs at most $C\sqrt{m/b}$. The lag estimate and the trivial bound $D\le4N$ for $m>b$ now yield
$$
                        D(m,n)\le C(m+n)/b . \tag{4}
$$

## 1.3. Geometry and cost

Use Yu's staggered squares in the time-zero slice. The square $W_{ij}$ based at $(2R+i,i,j)$ follows $+x,+y,-x,-y$ with sides $4R$, $0\le i,j<R$. The horizontal rows and vertical columns distinguish squares in each layer. Connect to each base by the first path above with $s=R$ followed by $2+i$ additional $x$ steps. These connectors $P_{ij}$ avoid all square edges. Their multiplicities $n_e$ obey $\sum n_e^2\le CR^4$. Use noisy words as in (3) and let $\mathcal D$ denote traceless Hermitian imaginary part. Put
$$
 Z=\frac{\sqrt b}{R^2}\sum_{ij}
   \mathcal D(P_{ij}W_{ij}P_{ij}^*),\qquad
 g(Z)=\|Z\|\quad\text{or, for the odd trial in }SU(3),\quad
 g(Z)=\lambda_{\rm mid}(Z).
$$
For $j=1,2$ take $G_j=\sin(j g(Z))$, $f_j=\mathbb E_\xi G_j$. The functions are real, gauge invariant after noise averaging, and have the stated parities since conjugation sends $Z$ to $-Z^T$. Both choices of $g$ are 1-Lipschitz, including at ties.

A square derivative costs $C\sqrt b/R^2$ on each of $16R^3$ edges. For a connector derivative replace $W$ by $W-I$ since $\mathcal D(PP^*)=0$. By (3)–(4) the latter difference has root mean square at most $C\sqrt{R/b}$. Thus the derivative on a connector edge costs at most $C n_e(\sqrt b/R^2)\sqrt{R/b}$ in root mean square. Lipschitz bounds give these estimates almost everywhere without differentiating eigenvectors. Squaring and summing in (2) gives
$$
             \mathbb E\operatorname{Var}_\xi G_j\le C(1/R+R/b)\le C/R . \tag{5}
$$
This proves (1) for each candidate.

## 1.4. Conditional variance and the two frequencies

Here are the details of the local change, adapted from [6476, section 3](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/3-frame.md) and [section 4](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/4-trials.md). In $[0,8R]\times[-2R,6R]^3$ use the tree from the least corner following axes $x,y,z,t$ in order. Every straight segment in this gauge is within $C\sqrt{R/b}$ of identity in root mean square by removing later coordinate offsets in reverse order with at most three rectangles from (4). Write $v=(y,z,t)$ and
$$
 w(v)=\prod_{r=y,z,t}(1-\operatorname{dist}(r,[0,R-1])/R)_+ .
$$
The tube $S$ consists of the $x$ links at $3R\le x<6R$, $w(v)>0$. It misses the tree. All transverse links and the change of gauge are fixed by its exterior.

At each active $x$ interpolate a fixed traceless Hermitian $B$ across the transverse box. Start with $B$ at the eight corners. For each successive dyadic halving from $8R$ down to one, align old coordinates and round midpoint coordinates independently in either direction with equal weights. Average old values transported back along coordinate paths in fixed order by adjoint action. Values $B_v$ depend linearly on $B$ and have norm at most $\|B\|$. For unit $B$ the maximum root mean square $D_s'$ of the discrepancy across a grid edge of spacing $s$ after straight transport satisfies
$$
 D'_{8R}\le C\sqrt{R/b},\qquad D'_s\le D'_{2s}/2+C\sqrt{s/b}.
$$
Indeed reorder the edge axis first at cost at most two swaps per path by (4). Couple the transverse rounding choices. Half the midpoint paths backtrack exactly across the edge and half use the full $2s$ segment. Moving this segment past the other steps uses at most two $2s$ by $s$ rectangles, leaving half the old discrepancy. Hence $D'_1\le C/\sqrt b$. Comparison with the original constant at each refinement gives $\|B_v-B\|_2\le C(1+\log R)\sqrt{R/b}$. Bounds with the supremum over unit $B$ inside the expectation at a fixed site or edge follow by expansion in a fixed finite basis.

Put $F_v=w(v)B_v$, $a_R=3R\sqrt b$. Change the tube links by left multiplication by $\exp(ih F_v/a_R)$, rotating their noises the same way. For fixed $B,h$ this preserves conditional Haar and Gaussian reference. To control the log density $A(h)$ take a face with transverse tail link $V$, head link $V_1$, parallel links $U_v,U_{v'}$ and put
$$
 X=(U_v V_1 U_{v'}^*)^*,\quad Y=V^*,\quad L D=i(D F_v-F_{v'}D)/a_R.
$$
The changed trace is $\langle X,e^{hL}Y\rangle$ in the real matrix inner product. Skew adjointness bounds its second derivative by $\|LX\|\|LY\|$. For unit $B$, $\|LY\|\le(R^{-1}+\|B_v-\operatorname{Ad}V B_{v'}\|)/a_R$ and $\|LX\|\le\|LY\|+2\|I-U_p\|/a_R$. Summing the unit-ball suprema gives $|A''(h)|\le J\|B\|^2$ with $\mathbb E J\le C bR^4 a_R^{-2}(R^{-2}+1/b)\le C$. Differentiating the invariant conditional partition integral twice in basis directions gives $\mathbb E\|\partial_h A(0)\|^2\le C$, viewing that derivative as a linear functional of $B$. Thus on an event of probability at least $7/8$ the density ratio is at least $1/2$ for $\|B\|\le3$, $0\le h\le\delta$ for small fixed $\delta$.

By equivariance of the noisy contraction only the $3R$ positive bottom links in each square see rotations, all with $w=1$. Differentiation inserts $iB_v$ in each such position with total scalar weight $(\sqrt b/R^2)R^2(3R)/a_R=1$. At $h=0$ prefixes and suffixes differ from identity in root mean square by $C(1+\log R)\sqrt{R/b}$ by splitting into straight pieces and using (3) and the tree estimate. Rotations up to $\delta$ add at most $C\delta/\sqrt b$ by telescoping. Substituting $B$ for $B_v$ therefore gives
$$
 \mathbb E\sup_{\|B\|\le3}\|Z(\delta,B)-Z(0)-\delta B\|
 \le C\delta((1+\log R)\sqrt{R/b}+\delta/\sqrt b).
$$
No maximum over the growing number of links occurs inside an expectation. For large $R$ this error is at most $\delta/16$ pointwise on a joint event with the density bound of probability at least $1/2$, by Markov.

For the norm choose $B$ in the unit direction of $Z(0)$, arbitrary unit direction at zero. For the middle eigenvalue use $B=I-3vv^*$ with a lowest unit eigenvector $v$, increasing the two upper eigenvalues by $\delta$ even at a tie. Replace either direction by a member of a fixed finite $1/4$-net. On the joint event some member gives $u=\Delta g$ in $[\delta/2,2\delta]$. Since $\max(|\cos x|,|\cos(2x)|)\ge1/2$ for every $x$, Taylor's theorem for sufficiently small $\delta$ gives
$$
 \sum_{j=1}^2|\sin(j(x+u))-\sin(jx)|^2\ge c\delta^2 .
$$
This avoids a flat response when one frequency has zero derivative.

Partition by first successful net member. For any pair of original exterior functions $g_j$ compare the two endpoints through these unchanged functions. On each part change variables by the **fixed** net member, bounding the image error integral by twice the full error integral by the density ratio. With $M$ members this yields $c\delta^2/2\le(2+4M)\sum_j\mathbb E|G_j-g_j|^2$. Take $g_j=\mathbb E(f_j\mid S^c)$, subtract the two conditional noise variances (5), and take $R_0$ large. At least one $f_j$ has $d_f\ge d_*>0$. Both candidates are kept in the later measure, so its definition needs no choice based on the limiting law.

[2. Occupation of genuine energy intervals](2-annuli.md)
