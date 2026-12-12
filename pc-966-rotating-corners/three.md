# Threefold symmetry and the remaining obstruction

Use the notation of [the main proof](branch.md). This extension is conditional only at the last alternative.

**Reduction.** The whole smooth $m=3$ branch satisfies
$$
 H<4.4,\qquad R_{\min}/R_{\max}>e^{-4.4/3}.
$$
Every escaping sequence has a subsequential, noncircular positive-area limit in the original normalization. For each such limit either the three outer tips are right-angle stagnation corners, or the entire boundary is regular with a radial tangent at a point $\pi/2<x<\pi$ in normalized strip angle (and its symmetry copies), and $0<\Omega_*<1/4$. In particular $\limsup_{s\to\infty}\Omega(s)\ge1/4$ would suffice for the remaining existence question.

## Compactness without the speed estimate

The same first-hit argument now uses $M=4.4$, 1760 subdivisions in each variable and the 38 intervals of cuts3 in [bounds.py](bounds.py). The threshold $t=3M/8=1.65$ is grid aligned. The two coefficients $v$ are $0.66$ and $0.98$. This only proves a height barrier. It gives no upper bound of $3/4$ on $c$.

Use the compactness argument in Section 4 of the main proof up to the completed graph. There is an alternative way to exclude an outer vertical segment without (8). If its positive length is $z_0$, the limiting patch is supported in the closed disk of radius $e^{-z_0/3}$ in outer units. On the ray outside that disk the physical relative stream function is real analytic in radius and would be zero on an interval. It would then be zero up to infinity. This is impossible from its far field, which contains the nonzero mass times $\log r/(2\pi)$ in addition to the rotational quadratic and a constant. Thus the segment is absent. The same integral cancellation (4) now excludes a disk and yields $c_0>0$ in the limit. The inscribed-disk comparison excludes an inner vertical segment.

At every interior angle (4) gives $U_x<0$. The completed monotone graph is therefore locally a regular level curve, even if one initially allows radial segments. To justify the identification, the nonzero angular derivative gives a unique local angular coordinate as a function of height. The continuous completed graph runs through those heights, with no horizontal interval by (4). The two sides are precisely the two phases. On the axes the arms meet continuously. The limit is a Jordan boundary with the original boundary equation. It is rectifiable by monotonicity. Rotation gives a weak solution also at the tips by integration on the regular arcs and removal of small disks around the tips.

If the outer tip is nonstationary, the entire boundary is regular and compact. The rigidity theorem quoted as Theorem A in [Wang, Zhang and Zhou](https://arxiv.org/pdf/2306.03498) then forces $\Omega_*>0$, as radial symmetry about any center is impossible for this noncircular simply connected threefold patch. We already have $\Omega_*<1/2$ by $c_0>0$. If the outer tip is stationary, then $c=c_0\le Q(4.4)<1/a$ by integrating the positive rim kernel over full angular slices (its full mean is one). Thus again $0<\Omega_*<1/2$. The same local regular-point bootstrap as in the main proof yields analyticity of all regular arcs. A radial segment would then propagate along a connected regular arc by analyticity. This contradicts the nonzero radial derivative at its inner tip, or closedness if the entire curve is regular. Hence the graph is continuous and the convergence is uniform.

## If the outer tip is stationary

The local angle proof in Section 5 of the main proof can be adapted without (8). In those coordinates $h$ is continuous increasing. On any small circle the patch occupies a sector about the positive vertical direction, possibly very narrow. Its second angular moment is nonpositive. Thus $J(r)$ is nondecreasing as $r$ decreases. If unbounded, it tends to positive infinity. The expansions then give $h(d)/d\to1$, $U_z<0$ on the punctured graph near the tip, and $h'(d)\to1$.

Suppose instead $J$ stays bounded. Then $|\nabla U|\le Cr$ near the tip, and $U(d,0)\ge c_1d^2$ by (4). As in the main proof this forces $h(d)\ge c_2d$. Thus the sector half-angle $\alpha(r)$ stays bounded away from $\pi/2$. Boundedness of $J$ gives
$$
 \int_0^{r_0}\alpha(r)\,\frac{dr}{r}<\infty
$$
because $\sin(2\alpha)$ is bounded below by a positive multiple of $\alpha$ on this interval. In particular $1_D(r\,\cdot)\to0$ in local area as $r\downarrow0$, by polar integration. Rescale $U$ by $U(r\,\cdot)/r^2$. The expansions and local Poisson estimates give subsequential local $C^1$ convergence to a smooth $V$ satisfying $\Delta V=-2\Omega_*$. For each $z>0$ the horizontal half-width of the patch at height $rz$ is $o(r)$. Indeed that width is nondecreasing with height, so a width at least $\delta r$ along a subsequence would give a positive scaled area between heights $rz$ and $2rz$. Consequently the boundary equation gives $V(0,z)=0$ for $z>0$. Also $V(d,0)\ge c_1d^2$ and $V(0)=|\nabla V(0)|=0$. The two second derivatives at zero now have sum strictly positive, contradicting the Laplacian. This rules out bounded $J$ and proves the corner claim.

## If the outer tip is regular

By HMW (1.3) some point has $\Phi_r=0$ in the limit. Both axes have nonzero radial derivative. This point is a radial tangency since the angular derivative is nonzero. The strip estimate (7) excludes $0<x\le\pi/2$. At the midpoint use smooth points at exactly that angle on the approximants and uniform graph convergence.

For $\pi/2<x<\pi$ the bound leading to (8) is **strict**, even in the limit. Indeed on the smooth approximants at this fixed angle, use the first negative integral of HTZ Lemma 5.4 on $z/8\le s\le z/4$, with $z=g(x)$ tending to a positive number. There the Poisson integral over $[x-b(s),x+b(s)]$ contains $[0,2x]$. Beyond $[0,\pi]$ there is a fixed extra length $2x-\pi>0$, and the Poisson kernel at height $z-s$ has a uniform positive lower bound. This supplies a strictly positive surplus in the lower estimate for $-U_z$. Thus even $c=1/(2a)$ would give $-U_z>0$ at that angle. A regular radial tangency forces $c>1/(2a)$, i.e. $\Omega_*<1/4$.

No argument here excludes this last regular alternative or guarantees a sequence meeting the speed criterion. The order-three question remains open in this work.
