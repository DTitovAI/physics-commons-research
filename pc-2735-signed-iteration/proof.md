# A signed iteration for an isolated threefold vortex with right-angle corners

Denis Titov (Independent researcher) · [PC-2735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2735) · Partial result for independent mathematical review

## The result and its limits

Write $d=\pi-x$, $h(d)=g(\pi-d)$ on $[0,\pi]$ and use even periodic extension. Put $a=2\mu$. Use the polygon $H$ and width $w$ specified below. For every real parameter satisfying
$$
                     |\mu-1/3|\le 1/4000000,                            \tag{1}
$$
there exists exactly one fixed profile in $|h-H|\le w$. It belongs to the class in the question. It is continuous, strictly increasing on the half interval, has $h(d)/d\to1$ at the tip and $1.6346<h(\pi)<1.6716$. At $\mu=1/3$ it gives a threefold rotating patch with right-angle corners, isolated in area of symmetric difference among all normalized profiles of the question at this parameter. Section 5 gives a residual estimate for arbitrary profiles in the band.

The uniqueness assertion is local. Other profiles outside this neighbourhood have not been excluded. No global branch is assumed to enter the neighbourhood. The physical threefold interpretation is for $\mu=1/3$ only.

[Huang, Tong and Zheng](https://arxiv.org/abs/2608.13134) supply the formulation and small-parameter theory. The earlier [branch-limit work on PC-966](https://github.com/OpenRSI-Foundation/physics-commons/issues/662) motivated comparing potentials and tip normalizations together. The [review of issue 921](https://github.com/OpenRSI-Foundation/physics-commons/issues/921#issuecomment-7705421055) identified a missing term in my source derivative, invalidating the original comparison. It suggested retaining cancellations. Here the full derivative is used, and an explicit countercheck of the truncated expression is in [variation.py](variation.py). There is no assumption that one step preserves the entire band.

## 1. Coordinates and differentiation

Prepend the zero triple to [center.txt](center.txt). Each row gives exact decimal values $(d_i/\pi,h_i,w_i)$. Interpolate the widths and heights linearly to get $w,J$ respectively. Join $\exp((-h_i+\mathrm i d_i)/3)$ to successive vertices by straight segments. Write the radial function of this polygon at angle $d/3$ as $\exp(-H(d)/3)$. Reflect and rotate to complete the polygon. Put $d_*=d_1/1024$ and $d_b=d_{16}$. For the distance between profiles use $\|u-v\|_w=\sup_{d>0}|u(d)-v(d)|/w(d)$.

The [geometric checks](polygon.md) give $\|J-H\|_w<0.007$, $0.001d<w(d)<0.08d$, $w<0.02$, $H-w>0$ for $d>0$, and $H+w<2$, $H+w\le1.13d$. The first segment has $0.964d\le H-w\le H+w\le1.109d$.

Use $D(s,y)=\cosh s-\cos y$, $E_s=e^{-as}$, $Q(z)=\int_0^z E_s\,ds$, and
$$
 P=\sinh s/D(s,y),\qquad
 L=\log D(s,y)-\tfrac12\log D(z-s,d-y)-\tfrac12\log D(z-s,d+y).
$$
Folding the original period gives the following residual, equal to $2\pi$ times the difference of the two sides at observation $(d,z)$, with the following notation.
$$
 C=L+z-Q(z)(1+P),\quad
 F_a(d,z;h)=\int_0^\pi\int_0^{h(y)} E_s C\,ds\,dy,\qquad
 R_a=e^{az}F_a.                                                         \tag{2}
$$
In the following boundary integrals set $s=h(y)$.
$$
 W_a=\int_0^\pi E_s(z+L)\,dy,\qquad
 D R_a[\dot z,k]=e^{az}\left(-W_a\dot z+\int_0^\pi E_s C k(y)\,dy\right).       \tag{3}
$$
The second term is differentiation of the moving upper limit with the observation held fixed. In particular $C=(L-QP)+(z-Q)$. For the first term use $L_z=P-L_s$ and $aQ=1-E_z$. Integration by parts gives $F_z+aF=-W_a$ because $\int_0^\pi L|_{s=0}\,dy=-\pi z$ by the angular mean of the log.

These identities along straight segments hold for measurable sources in the band. In the volume integral, translation of a logarithmic gradient is continuous locally in $L^1$ in two dimensions. In the boundary integral, an angular logarithm dominates each moving log singularity independently of the heights. The product of $P$ with a source variation $O(w(y))$ stays bounded near zero. These facts give differentiation along the segment by the fundamental theorem of calculus, with the exceptional angular slices discarded. They also give joint continuity of the spatial derivatives of the volume potential at positive observation angles.

## 2. A signed comparison on a continuum

Here and below all pairs of observation and source heights in the band are allowed independently. Define
$$
 {\cal A}_{d,z,h}v=\frac{\int E_s C w(y)v(y)\,dy}{w(d)W_a}.
$$
For $0<d<d_b$ the [estimates](parameter.md) give $W_a>0$,
$$
 wW_a-\int E_s|C|w(y)\,dy > e^{aw(d)}|F_a(d,H(d);H)|,\qquad
 \|{\cal A}_{d,z,h}\|\le0.99.                                         \tag{4}
$$
Only the first factor $w$ on the left is evaluated at $d$.

On $d_b\le d\le\pi$ take a partition into intervals $I_i$ and a real signed matrix $K$ supplied by [the enclosure calculation](bounds.md). At shared endpoints assign the right interval except at $\pi$. Define $\mathcal K$ on bounded measurable functions by setting its output on $I_i$ equal to $\sum_j K_{ij}\operatorname{avg}_{I_j} v$ and its output on the tip range equal to zero. It ignores values below $d_b$. For $d\in I_i$ the certificate and [parameter estimates](parameter.md) give $W_a>0$ and
$$
 \|{\cal A}_{d,z,h}-{\cal K}_{d}\|\le e_i+0.0004,\quad
 \frac{e^{aw(d)}|F_a(d,H(d);H)|}{w(d)W_a}<0.022,\quad
 w(d)W_a>0.00299d^2.                                                   \tag{5}
$$
Here the norm takes the supremum over **all** measurable $|v|\le1$, including variation inside each cell. With $b_i=e_i+0.024$ and entrywise absolute values the finite certificate gives
$$
       \sum_{j=0}^{9}|K^j|b+|K^{10}|{\bf1}<0.98{\bf1}.                 \tag{6}
$$
The order of operations matters. Products precede absolute values. Since averages reproduce cell constants, the $j$th power of $\mathcal K$ for $j\ge1$ acts by $K^j$ on the vector of cell averages. Thus the same bound works on arbitrary bounded inputs and arbitrary pointwise defects bounded on each cell by the corresponding entry of $b$.

## 3. Existence without a one-step invariant band

Start with $h_0=J$. Once $h_n$ has been constructed, look for the root $R_a(d,z;h_n)=0$ in the closed observation interval. At zero always set $h_{n+1}(0)=0$. At every positive angle the residual is strictly decreasing in that interval by (3). On the tip range the endpoint signs follow by integrating (3) from $(H(d),H)$ to $(H(d)\pm w(d),h_n)$ and using (4). The ratio of the initial exponential factor to any on the path is at most $e^{aw(d)}$.

For the other angles set $x_n=(h_n-H)/w$ and take a trial $z=H(d)+w(d)v$, $|v|\le1$. Integrate (3) on the same straight path, now ending at $(z,h_n)$. Divide by $w(d)\int_0^1 e^{az_t}W_{a,t}\,dt>0$. The resulting normalized residual is
$$
                   -v+\mathcal K x_n(d)+r_n(d,v),\qquad
                   |r_n(d,v)|\le b_i.                                 \tag{7}
$$
Indeed the kernel term is a positive weighted average of the normalized rows, to which (5) applies. The central residual is covered by the second inequality of (5). The defect can depend on the trial value.

At each earlier successful step the actual output satisfies $x_{j+1}=\mathcal Kx_j+r_j$ on the bulk with the same defect bound. In (7) expand back through these identities. If at least ten steps including the trial step are available, the absolute value of the last two terms together is at most the left side of (6), using $\|x_{n+1-10}\|_\infty\le1$. With fewer steps the last term is bounded by $|K^{n+1}|(0.007{\bf1})\le |K^{n+1}|b$, also covered by (6). The zeroth power bounds the current, possibly point-dependent error. Consequently at $v=-1$ the residual is positive and at $v=1$ it is negative. This proves existence of each successive root by induction and keeps the orbit inside the original band.

In fact every initial source with $\|h_0-H\|_w\le0.024$ can start this same induction. The proof needs only the bound $|x_0|\le b_i$ on the bulk and membership in the band on the tip range.

The selected roots depend continuously on $d>0$ by strict decrease and continuity, and tend to zero at the tip. If a source is nondecreasing and continuous, each proper nonempty superlevel arc is centred at $\pi$ in the extended coordinate. For $0<d<\pi$ convolution of such an arc with $-\log D(z-s,\cdot)$ has positive derivative toward $\pi$. The difference of its endpoint values has that sign since $\cos(d-\alpha)-\cos(d+\alpha)=2\sin d\sin\alpha>0$ for the complementary arc of half-width $\alpha\in(0,\pi)$. Differentiation follows by slicing first, since the spatial gradient is locally integrable. A positive measure of heights gives proper arcs. All other terms are independent of $d$. Thus $F_d>0$ there and the implicit derivative of the root is positive. The linear interpolant starts this induction. Other starting profiles satisfying the smaller distance bound need only be measurable for the convergence argument. Monotonicity of the limit then follows from convergence to the same solution.

## 4. Convergence and uniqueness

Compare two sequences of successful roots in the band. They can be two translates of the sequence just constructed, or constant sequences given by solutions. Write $v_n$ for the difference at step $n$ divided by $w$, and $s_n=\|v_n\|_\infty$. Integrate (3) between the two source-output pairs with zero residuals. On the tip range $|v_{n+1}|\le0.99s_n$. On $I_i$ the same argument as in (7) gives $v_{n+1}=\mathcal K v_n+\epsilon_n$, with $|\epsilon_n|\le b_i s_n$. Unrolling ten steps gives
$$
             s_{n+10}\le0.99\max_{n\le j<n+10}s_j .
$$
If the maximum on one disjoint block of ten is $M$, the first value in the next block is at most $0.99M$. Applying the same inequality successively gives the same upper bound for all ten values in the new block. For two translates the initial bound 2 is independent of the shift. This is the Cauchy criterion in the weighted norm. The continuous band is complete in that metric. The limit solves the equation by dominated convergence at each fixed angle and is nondecreasing. Applying the angular argument once more gives strict increase. The constant-sequence comparison proves uniqueness, including for measurable competitors solving the equation pointwise in the band. [The endpoint analysis](isolation.md) proves the right angle and area isolation.

## 5. Stability of the equation in the band

Set $\ell(d)=1+\max(0,\log(d_*/d))$ and $\mathscr R_a(h)(d)=R_a(d,h(d);h)$. For any two measurable profiles in the band,
$$
 \|f-g\|_w\le16000\sup_{d>0}
 \frac{|\mathscr R_a(f)(d)-\mathscr R_a(g)(d)|}{d^2\ell(d)}.              \tag{8}
$$
Indeed suppose the norm on the left is $M>0$ and the supremum is at most $M/16000$. Apply (3) to the two graph points with $v=(f-g)/(Mw)$. On the bulk $v=\mathcal K v+\epsilon$, with $|\epsilon|\le e_i+0.0004+1/(16000\cdot0.00299)<b_i$. Equation (6) gives $|v|\le0.98$ there. On the tip range the [remaining margin after reserving one percent of the diagonal](parameter.md) exceeds $d^2\ell(d)/16000$. Hence $|v|\le0.99$ there. This contradicts the normalization. The supremum is finite by the tip expansion in [isolation.md](isolation.md) or by the boundary estimates. In particular the solutions depend Lipschitz continuously on $\mu$ in (1), by (8), the [bound on the parameter derivative](parameter.md) and the equation for the comparison solution.
