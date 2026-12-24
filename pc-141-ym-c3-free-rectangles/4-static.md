# 4. Returning from a trial field to the straight Wilson line

Consider a specific class of free-box limits. For each finite free spatial box send both time ends to infinity first. Next send the spatial faces to infinity along any locally convergent subsequence of these cylinders. These are free-box subsequential limits by diagonal selection on a countable dense family of continuous cylinder functions. Fix the time axis so that T counts time steps, independently of the relative sizes of R and T.

For $k=\lfloor b^{1/32}\rfloor$, $1\le R\le k/2$, b sufficiently large, we claim in these limits
$$
 \mu W(R,T)\ \ge\ (1-C/k)\exp\{-(a_R+C/k)T/b\}
 \qquad (T\ge1).                                             \tag{7}
$$
The constant is uniform. The proof uses the network and path constructions in [Kim, sections 3, 6, 7](https://github.com/hyungyu-kim-physics/pc-141-wilson-static-pair-release/blob/225049dd5cc8cae71137966579e85f4eae07703d/submission/PC-141-Final-Technical-Note.tex) with a tangential derivative estimate and a spectral cutoff for the original connector. We use no spatial translation invariance of the state.

## Slice law

On a finite spatial box use product Haar on the link array X. Write $a(X)$ for the positive square root of its spatial weight. The transfer kernel in temporal gauge is
$$
 K(X,Y)=a(X)a(Y)\exp(b\, X\cdot Y)
$$
with the real Frobenius inner product summed over links. Indeed changes of frames along open time lines eliminate temporal links and preserve Haar measure. The kernel is compact and positive semidefinite by the tensor power series in the real inner product. It is strictly positive pointwise, so its largest eigenvalue $\lambda$ is simple with a strictly positive normalized eigenvector $\Omega$. This follows also by taking absolute values in the Rayleigh quotient and excluding a sign-changing maximizer. Free temporal end vectors a have positive overlap with it. Hence the infinite-time law of adjacent arrays has density $\Omega(X)K(X,Y)\Omega(Y)/\lambda$.

Use the operator $B=K/\lambda$ componentwise on matrix fields with integrated Hilbert inner product $\operatorname{Tr}(U^*V)/3$. Set $p=P\Omega$ where P is the straight R-step spatial transporter, so $\|p\|=1$. The temporal-gauge formula for a rectangle is exactly $\langle p,B^T p\rangle$, real and nonnegative. Its derivation multiplies the two connector matrices at the relevant slices, with one reversed, and integrates the T intervening transfers. Both p and the trial below are equivariant under slice frame changes. We can work on the full Hilbert space.

For fixed b take the spatial box large enough around the paths for all buffers in part 2. Gauge-invariant local energy estimates pass from the finite-time law to the cylinder. Therefore spatial plaquette chords have $L^2$ norm at most $C b^{-1/8}$ by time invariance and (2).

## Two increment estimates

Let $\Delta=Y-X$ in real coordinates. For any one link $\|\Delta_e\|_{L^4}\le C b^{-1/2}$. For a bounded real array field f, setting $x=f(X)\cdot\Delta$, $y=f(Y)\cdot\Delta$ gives
$$
 \mathbb E xy\le b^{-1}\mathbb E[f(X)\cdot f(Y)].                 \tag{8}
$$
Indeed apart from a constant the adjacent law is a symmetric sandwich of $H(X,Y)=\exp(-b\|X-Y\|^2/2)$ between copies of $a\Omega$. This Gaussian kernel on the ambient real space is the inner product of translates of one normalized Gaussian in $L^2$, proportional to $\exp(-b\|z-X\|^2)$. Multiplying by $\exp(u\cdot\Delta)$ replaces X in H by $X+u/b$ and gives a scalar $\exp(\|u\|^2/(2b))$. Translating both sides leaves H unchanged, so Cauchy–Schwarz bounds the moment by that scalar. Fourth moments follow coordinatewise. For (8) take the squared norm of the feature integral differentiated in direction $f(X)$ on the feature alone. The mixed kernel derivative is $H(b f(X)\cdot f(Y)-b^2xy)$. All derivatives exist in feature norm and the integrals are on a compact set. Compare [the translated Gaussian estimate](https://github.com/DTitovAI/physics-commons-research/blob/fd768724ae33cbd73f343e6f6b1acc8ca239a9d7/pc-141-ym-c6-plaquette-window/1-reflection.md), [Jinbo Zhang 4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243) and Kim (8).

## Trial and derivative

Use the free current h of part 3 with $r=R e_1$. Take the coordinate tree rooted at 0, including the straight path to r. For each positive edge $ij$ outside the tree, take the tree walk from 0 to i, the edge, the tree return from j to 0, then the straight connector to r. Assign it coefficient $h_{ij}$. Include the original straight path with coefficient making the sum one. The signed edge counts of this combination agree with h off the tree and have divergence d. The difference on the tree is divergence-free and therefore zero by stripping leaves. The sum of absolute coefficients is $O(k)$ and every walk has length $O(k)$.

Let S be this linear combination of path matrices, with no pointwise normalization. In a tree frame P is identity and each off-tree link differs from identity by $O(k b^{-1/8})$ in $L^2$, by the plaquette-swap estimate and the spatial chord bound. Thus
$$
 \|S\Omega-p\|\le C k^2 b^{-1/8}\le C/k^2.                     \tag{9}
$$
Let J(X) be the real differential of S applied to the orthogonal tangent projection of an ambient array increment. Use the unnormalized Frobenius metric on both arrays and output. Then
$$
 (\mathbb E\|J(X)\|_{\rm HS}^2)^{1/2}
 \le \sqrt{8\|h\|_2^2}+ C k^3 b^{-1/8}.                       \tag{10}
$$
To see this, compute in left tangent bases after a gauge fixing at X, keeping that frame change **fixed** during differentiation. The input and output changes are isometries. A derivative at one occurrence inserts $iT_a$ on a forward link and $-iT_a$ on the reversed link, on the corresponding side. In that tree frame the undifferentiated factors and the original link at the insertion contain at most one off-tree factor per walk. Replacing this factor by identity costs at most $C k b^{-1/8}$ in $L^2$ for each occurrence. There are $O(k^2)$ weighted occurrences in absolute sum, and just eight directions per occurrence. The remaining derivative columns are $h_e iT_a$ by signed counts. This proves (10), since tangent projection preserves the Hilbert–Schmidt norm of the tangent differential.

Write $x=J(X)\Delta$, $y=J(Y)\Delta$ as real output vectors and $D_S=S(Y)-S(X)$. We have
$$
 \|D_S-x\|_{L^2}+\|D_S-y\|_{L^2}\le C k^3/b .
$$
In fact the component of a one-link increment normal to the tangent plane at either endpoint is bounded by C times its squared length, by a smooth local graph for the compact group and a diameter bound off the chart. Telescope each walk changing one factor at a time. Replacing the surrounding factors by those at a common endpoint costs at most a sum of pairwise products of increment lengths, since taking adjoints is real linear and all surrounding factors are unitary. This argument counts repeated occurrences as well. Each product costs $O(1/b)$ in $L^2$ by fourth moments, with $O(k^2)$ terms per walk before the coefficient sum.

By exchange symmetry and (8) summed over the rows of J,
$$
 \mathbb E|x|^2=\mathbb E(x\cdot y)+\tfrac12\mathbb E|x-y|^2
 \le b^{-1}\mathbb E\|J(X)\|_{\rm HS}^2+C k^6/b^2 .
$$
Hence $b\mathbb E\|D_S\|_F^2\le8\|h\|_2^2+C/k$ by (10) and the triangle inequality, since $k^3b^{-1/8}\le 1/k$. Let $s=S\Omega/\|S\Omega\|$. Stationarity and symmetry give
$$
 b\langle s,(1-B)s\rangle
 = \frac{b\mathbb E\|D_S\|_F^2}{6\|S\Omega\|^2}
 \le a_R+C/k,\qquad \|s-p\|\le C/k^2 .
$$
Here $\|h\|_2^2=2(G(0)-G(r))+O(1/k)$ and the denominator 6 includes color normalization and the Dirichlet form factor two.

## Spectral cutoff and force

Write $H=b(1-B)$ and let Q be its spectral projection on $[0,k]$. Markov's inequality for s gives $\|Qs\|^2\ge1-C/k$, so $\|Qp\|^2\ge1-C/k$. As $\|HQ\|\le k$,
$$
 \langle p,HQp\rangle\le\langle s,HQs\rangle+2k\|s-p\|\le a_R+C/k .
$$
On normalizing this restricted spectral mass the same estimate holds with a larger C. The rest contributes nonnegatively to the T-th moment of B. Jensen for $u\mapsto(1-u/b)^T$ on $[0,b]$ gives a lower bound $(1-C/k)(1-(a_R+C/k)/b)^T$. Increasing C gives (7), first on the cylinders and then in the indicated spatial limits. Using an additive $O(1/k^2)$ comparison of the T-th moments alone would lose the bound at very large T.

For fixed b and R the limiting moments are moments of a probability measure on $[0,1]$ by compactness, including moment zero. Its $L^T$ norms converge to the top of its support. Thus for $1\le R\le k/2$ the static potential $V_b(R)=\lim_{T\to\infty}-T^{-1}\log\mu W(R,T)$ exists and is finite. Combining (5) and (7) gives
$$
 |bV_b(R)-a_R|\le C/k .
$$
For any integer $R=R(b)\to\infty$, $R=o(b^{1/64})$, this implies
$$
 4\pi b R^2[V_b(R+1)-V_b(R)]\longrightarrow 8/3.              \tag{11}
$$
Indeed, integrating the Fourier kernel $1/(2\sum_{i=1}^3(1-\cos p_i))$ in the axial variable, or solving the one-dimensional difference equation at fixed transverse q, gives
$$
 G(R e_1)-G((R+1)e_1)=
 \int_{[-\pi,\pi]^2}\frac{e^{-R\alpha}(1-e^{-\alpha})}{2\sinh\alpha}
 \frac{d^2q}{(2\pi)^2},\quad
 \cosh\alpha=1+\sum_{j=1}^2(1-\cos q_j).
$$
Here $\alpha\sim |q|$ at zero and $\alpha\ge c|q|$ on the square. Rescaling by R and integrating the limit $e^{-|v|}/2$ gives $1/(4\pi R^2)$ to leading order. The differenced error after scaling is $O(R^2/k)=o(1)$.

This argument has a fixed order of limits. It gives no lower estimate (7) for general free states, makes no assertion of uniqueness, and does not let R go to infinity at fixed b in (11). In particular it gives no continuum force limit of the kind discussed in [Yu 4733](https://github.com/OpenRSI-Foundation/physics-commons/issues/4733).

## Longer separations without a sharp coefficient

There is also a larger range where one can retain the order of the temporal rate. Still take the time-first limits above. We show for some absolute $c_0,c_1,C>0$ and all sufficiently large b,
$$
 R\log(2+R)\le c_0 b^{1/4}
 \quad\Longrightarrow\quad
 \mu W(R,T)\ge \tfrac12 e^{-CT/b},\qquad c_1\le bV_b(R)\le C .
 \tag{11a}
$$
The upper bound (5) supplies the positive lower bound for $bV_b$. To prove the other direction, average paths spreading in two transverse dimensions, using the same slopes at every distance. Compare the shared-link principle in [6476, section 2.2](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/2-rectangles.md). What matters here is an additional squared-usage estimate for the **surface** between these paths and the straight line.

Use spatial coordinates $(j,y,z)$ with $0\le j\le R$. For two independent uniform numbers $u,v\in[0,1)$ put
$w_l=(\lfloor lu\rfloor,\lfloor lv\rfloor)$ and let $D_l$ be the nested transverse path through $w_0,\ldots,w_l$, taking y then z in each increment. At j use depth $m_j=\min(j,R-j)$. Go one axial step at transverse position $w_{m_j}$, then extend or retrace the final portion of the transverse path in the new plane to reach $w_{m_{j+1}}$. Let A be the average of the resulting transporters. The total path length is at most $3R$.

If $p_e$ is the probability of using a given link, then $\sum p_e^2\le C$. Indeed the chance of a fixed axial edge at depth m is bounded by $C/(m+1)^2$. For a single transverse change between depths $m-1$ and m the edge fixes the two coordinates of $w_{m-1}$ up to bounded choices, giving the same bound after changing C. The total usage per step is at most three and each depth is visited at most twice. The differential of A at any field has squared Hilbert–Schmidt norm at most $C\sum p_e^2$ by differentiating at each occurrence. The paths use each edge at most once. The Taylor estimate preceding (11) now has error $CR^2/b$ in $L^2$, since the weights sum to one. By (8),
$$
 \mathbb E\|A(Y)-A(X)\|^2\le C/b+C R^4/b^2\le C'/b.
$$

Slide each axial link from the ray back to the axis along $D_{m_j}$. Intervening transverse paths cancel by nesting. In this surface the expected multiplicity $q_p$ of a given plaquette in slab j, with transverse edge at sup radius d (minimum endpoint radius), obeys
$$
 q_p\le C\sum_{l=d+1}^{m_j} l^{-2}\le C/(1+d).
$$
Indeed the l-th increment can contribute at most once and specifies $w_{l-1}$ up to bounded choices. There are $O(1+d)$ such transverse edges per radius in the slab, whence $\sum q_p^2\le CR\log(2+R)$. First take the path average at fixed field and then use Cauchy–Schwarz on the resulting chord sum:
$$
 \|A-P\|_F^2\le \left(\sum q_p\|1-U_p\|_F\right)^2
 \le CR\log(2+R)\sum_{\rm slice}d_p .
$$
Here the last sum is over the spatial box of radius R containing the swept surface. Its expected value is at most $C b^{-1/4}$ by (2) applied to a space-time box of radius $2\lfloor b^{1/4}\rfloor$ and summing $\lfloor b^{1/4}\rfloor$ disjoint time translates, using stationarity in time alone. Choose $c_0$ small enough that $\|A\Omega-p\|\le1/10$. The unnormalized vector $A\Omega$ has H energy at most C by the step estimate. Its mass in norm above a sufficiently large constant energy is at most $1/10$. Thus p has squared mass at least $1/2$ below that constant. Restricting the spectral measure there proves the first inequality of (11a), uniformly in the cylinder and hence also in the stated limits.
