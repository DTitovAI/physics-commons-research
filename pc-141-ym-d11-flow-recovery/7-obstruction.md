# VII. Necessity of the shrinking-box budget

We construct two sequences whenever [condition (C)](proof.md) fails. They are translation invariant on the periodic mesh and use the exact nonlinear defining flow. They are comparison ensembles, not Wilson Gibbs measures. The idea is to match a fixed finite number of spatial differences in total variation, which deals even with arbitrarily sensitive functions of the matched values. This complements the quantized-flux polynomial tests in [Jinchen He #5946](https://github.com/OpenRSI-Foundation/physics-commons/issues/5946).

## 1. Invariant abelian fields and the flow

Fix an imaginary unit $J$. Only direction 2 has nonidentity links, of the form $\exp(J\theta_n)$ with $n$ the first lattice index. Let $b_n=(\theta_{n+1}-\theta_n)/a^2$ be real with zero sum. Use the unique mean-zero primitive for the initial $\theta$. Forces in direction 1 cancel between the two transverse signs by independence of coordinate 2. The other unoccupied directions also remain fixed. Differencing the evolution of $\theta_n$ in physical time gives exactly
$$
 \partial_t\theta_n=a^{-2}(\sin(a^2 b_n)-\sin(a^2 b_{n-1})),\qquad
 \partial_t b=\Delta_a\big(\sin(a^2 b)/a^2\big), \tag{18}
$$
where $\Delta_a$ is the one-dimensional centered Laplacian divided by $a^2$. The real lift is preserved by this prescription. Mean zero is conserved. Optionally apply independent Haar vertex gauges at time zero, which commute with flow as fixed gauge changes and leave the loop tests unchanged.

For any integer $K\ge0$ choose positive weights $w_l^+,w_l^-$ on $l=1,\ldots,K+2$ with
$$
 \sum_l (w_l^+-w_l^-) l^{2j}=0\quad(0\le j\le K),\qquad
 \sum_l (w_l^+-w_l^-) l^{2K+2}\ne0. \tag{19}
$$
Add and subtract a small multiple of a null vector to the all-ones vector, using invertibility of the full Vandermonde matrix. For each sign use independent centered Gaussian coefficients $A_l,B_l$ both of variance $w_l^\pm$ and let
$$
 b_n(0)=\sum_l e^{(2\pi l)^2\tau}
       \left(A_l\cos(2\pi l n a)+B_l\sin(2\pi l n a)\right).
$$
On fine meshes the samples have zero sum, and rotation invariance of each coefficient pair gives translation invariance including the primitive. The only nontrivial plaquettes have angle $a^2 b_n$. From $1-\cos x\le x^2/2$ and $N^4a^4=1$, the total initial energy is bounded by a constant depending on $K,\tau$ times the squared Euclidean coefficient norm. Thus a uniform exponential moment holds at some positive exponent, even after gauge averaging. Dissipation implies (T).

## 2. Strong matching of finitely many differences

At $\tau$ the field and all fixed forward differences in physical units converge uniformly on compact coefficient sets to samples of the corresponding derivatives of
$$
 b(x)=\sum_l(A_l\cos(2\pi l x)+B_l\sin(2\pi l x)).
$$
This holds also for first derivatives with respect to the coefficients. To prove it, give periodic data the sum of sup norms of scaled forward differences up to any fixed order. Shifted Leibniz makes this an algebra up to an order-dependent constant. Linear heat contracts the norm and $\|\Delta_a\|\le4/a^2$. On each bounded ball the power series for $\sin(a^2 u)/a^2-u$ and its first Fréchet derivative have norm $O(a^4)$. Duhamel up to the first exit from a ball of radius twice a common initial bound plus one gives a difference from linear heat of $O(a^2)$ up to time $\tau$, excluding exit on fine meshes. The differentiated equation gives the same order for coefficient derivatives by Gronwall. Finally the linear multipliers $\exp(-4\tau a^{-2}\sin^2(\pi l a))$ converge to $\exp(-(2\pi l)^2\tau)$, and scaled differences have the usual limiting multipliers.

Let $Y_N$ be the real vector of scaled forward differences of orders $0,\ldots,K$ of $b(\tau)$ at zero. Its limiting linear map from coefficients is onto. Even orders act by a Vandermonde system on the cosines and odd orders by one on the sines with a nonsingular extra frequency factor. By (19) the limiting Gaussian laws agree: mixed parities have covariance zero and other covariances use even powers through $2K$. In fact each law converges to this common law in total variation. Complete the limiting linear map with fixed linear coordinates to an invertible map, and complete the mesh maps with the same added coordinates. After linear normalization the maps converge to the identity in $C^1$ on any fixed closed ball. Truncate the smooth Gaussian density by a smooth cutoff compactly supported inside that ball. The maps are injective there for fine meshes by the Lipschitz bound on their difference from the identity. Their inverse converges uniformly near the support and the Jacobian converges uniformly to one (a slightly larger ball provides the margin). Change of variables gives convergence in $L^1$ of the transformed truncated densities. The discarded Gaussian mass can be arbitrarily small. Projecting proves the assertion for $Y_N$.

Couple the two $Y_N$'s to be exactly equal with probability tending to one, using the common part of the measures, then sample coefficients conditionally. The coefficient norms remain tight regardless of this coupling. Translation allows any common shifted start for the matched differences.

## 3. Invisible to the allowed local words

Suppose first $R_N\to\infty$ and on a subsequence $d_N R_N N^{-2} r_N^K$ stays bounded for some $K$. Use that $K$ in (19). On the matching event the field difference $g_n=b_n^+(\tau)-b_n^-(\tau)$ has zero forward differences through order $K$ at zero. Its order-$(K+1)$ scaled difference is bounded in probability uniformly over the lattice by §2. Repeated telescoping from zero, in either direction, gives
$$
 \max_{|n|\le R_N}|g_n|=O_{\Pr}(r_N^{K+1}).
$$
For instance each lower order has zero initial value and is bounded by $aR_N$ times the supremum of the next order on this same interval. A closed lifted word uses equally many forward and reverse direction-2 steps. Any constant part of the difference of the angles thus cancels. The trace difference is bounded by
$$
 \min\{2,\ d_N a^2 R_N\max_{|n|\le R_N}|g_n|\}.
$$
This tends to zero in probability even for the supremum over the words, hence also in expectation by boundedness.

If $R_N$ has a bounded subsequence, take $R_N\le R_*$ there and $K=2R_*$. Match at index $-R_*$ instead. Equality of the differences implies exact equality of the sampled $b$ throughout the interval on the matching event. Every local closed word then agrees for arbitrary length. In both cases take the two laws identical off the deficient subsequence, and trivial on any exceptional coarse meshes. This gives discrepancy tending to zero along the entire sequence.

## 4. A fixed circle still distinguishes the laws

The mean-zero primitive $\theta_n/a$ at time $\tau$ converges uniformly in probability to the mean-zero primitive of $b$ on the unit circle, by summation of the scaled first difference. Thus for any bounded-length approximations of a fixed small planar circle in directions 1 and 2 the limiting trace on the deficient subsequence is the cosine of the flux of $b$ through the disk. This follows directly from the ordered sum of link angles, convergence of line integrals as in V, and the planar Green formula. For a disk of radius $\rho$ the centered Gaussian flux has variance
$$
 V^\pm(\rho)=\rho^4 \sum_l w_l^\pm
  \left|\int_{|x|\le1,\ x\in\mathbb R^2}
            e^{2\pi i l\rho x_1}\,dx\right|^2.
$$
The expected traces are $\exp(-V^\pm/2)$. In the squared modulus the coefficient of $(l\rho)^{2j}$ is $(-1)^j(2\pi)^{2j}/(2j)!$ times the double integral of $(x_1-y_1)^{2j}$ over two unit disks, nonzero at every order. By (19) the first unmatched term is at order $\rho^{4+2K+2}$. Hence any sufficiently small fixed positive radius separates the expectations. The difference can be very small but does not vanish as the mesh is refined. This proves necessity in C.

[Scope and checks](audit.md) · [Statements](proof.md)
