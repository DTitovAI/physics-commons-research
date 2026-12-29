# Which side of a flat surface is rigid?

Use the conventions and the induced spin lift in [the operator lemma](proof.md). The dominant energy condition (DEC) here is the initial-data inequality $\mu\ge |j|_g$. Rigidity refers to the initial data. Spatial curvature by itself need not vanish on a hypersurface in flat spacetime.

## Theorem S

Let $G$ be a smooth spacelike graph in Minkowski space over $\mathbb R^3$, constant in height off a compact set. Let $S$ be the graph over the smooth connected boundary of a bounded domain $U$. Keep the full induced data $(\gamma,h,K_T,Z)$ and spin identification from the graph, taking the graph observer. Use the following two orientations separately, always identifying the stated normal with the outward normal of a proposed compact filling.

1. With normal **towards the unbounded component**, every smooth compact spin DEC filling with matching data has interior isometrically embedded as initial data in Minkowski space. The bounded piece of $G$ realizes a filling.
2. With normal **towards the bounded component**, there exists a smooth connected compact spin filling with exactly the reversed boundary data and $\mu>|j|$ **at every point**, including $S$. This works for arbitrary genus and for nonzero $K$. No convexity assumption is needed.

In both cases the two residuals $v_1,v_2$ vanish, hence the calibrated mass and energy of [C](README.md) vanish. The **strict** index $i(0)$ is respectively $0$ and $-2$. In particular the signed pair vanishes in the first case and is strictly positive in the second. Both index tests persist in every smooth boosted frame. Thus on this class, given that a graph realization exists, the boundary count alone decides which filling conclusion holds.

The orientation is part of the input. The two lists have $h,Z$ of opposite sign. We do not assert that the same oriented list has both filling conclusions. The second result gives existence of a strict filling, without classifying every filling on that side.

### Scope of the graph hypothesis

In particular one can start with any smooth compact connected **acausal** spacelike surface embedded in Minkowski space, with a prescribed smooth future normal observer. Acausal here excludes all distinct null-separated pairs as well as timelike pairs. Spatial projection is an injective immersion, hence an embedding onto a closed surface $\Sigma$. The height on $\Sigma$ has a strict uniform Euclidean Lipschitz constant below one. For distant pairs this follows from compactness and acausality, and near the diagonal from the spacelike tangent planes. For a prescribed normal $n=(n^0,\mathbf n)$ the required ambient gradient on $\Sigma$ is $\mathbf n/n^0$, since orthogonality fixes its tangential projection. Extend the height to a tubular neighborhood by adding its specified normal derivative times signed distance to its value at the nearest point. The gradient is strictly below one in a thin tube. On a smaller closed tube the extended height is still globally Lipschitz with a constant below one. Otherwise take pairs from shrinking tubes and pass to a limit, using a straight segment in the original neighborhood in the coincident-limit case.

Add constant height zero outside a sufficiently large ball to these prescribed values, retaining a Lipschitz constant $c<1$. Extend to all of space by the infimum of the cones $f(y)+c|x-y|$ over the prescribed set. Smooth by convolution, which does not increase the Lipschitz constant. On a smaller tube patch back the original function near $\Sigma$ using a fixed cutoff. The patch is spacelike for sufficiently small smoothing scale by smooth convergence on this tube. The exterior stays constant sufficiently far away. This gives the required graph and normal, with both extrinsic forms and the normal connection on the surface determined by the same embedding and observer. Use the two sides of $\Sigma$ as above. This extension adapts the graph argument in P §4 to prescribed first jets.

### Prior theorem on the first side

Apply [Kazaras, Khuri and Lin, Corollary 1.6](https://arxiv.org/pdf/2508.17585#page=6) to the asymptotically flat **exterior** graph. Its inward normal points from the boundary into this exterior. The spin extension is assumed, the metric matches and the normal identification has zero discrepancy in both mean curvature vector and normal connection. Thus (1.12) holds with equality. The corollary gives conclusion 1, even with weaker matching. We use their theorem here. The second side lacks this exterior identification.

### Proof on the second side

**A compact extension with a region of strict inequality.** Keep the exterior of the graph, including a large flat annulus where $K=0$. Close its outer end by a smooth cap. For details, measure distance $x$ outwards from the new pole and take $dx^2+r(x)^2d\omega^2$, $K=0$. First work in units where the transition ends at $x=1$. Choose a smooth nondecreasing angle $\theta$ equal to $x$ for $0\le x\le3/4$, strictly between $0$ and $\pi$ on $(0,1)$, equal to $\pi$ for $x\ge1$ with all derivatives zero at 1. For example interpolate $x+(\pi-x)\chi(x)$ with a smooth increasing cutoff on $(3/4,1)$. Set
$$
 r(x)=\int_0^x \cos\theta(t)\,dt.
$$
Here $r(1)\ge\sin(3/4)-1/4>0$. Concavity gives positivity in between, and $r=\sin x$ near the pole. The density
$$
 \mu=(1-r'^2)/r^2-2r''/r
$$
is positive through $0\le x<1$, with its smooth value at the pole. For $x\ge1$ the metric is Euclidean with radius decreasing at unit rate. Rescale by $r_L(x)=Lr(x/L)$, choosing $Lr(1)$ in the flat end of the exterior. Join at that radius, with increasing graph radius corresponding to decreasing $x$. The jets match to every order. The resulting compact manifold inherits the exterior spin structure, since the spherical seam has the unique spin structure. It has DEC and is vacuum from $S$ through the seam.

**A strict subharmonic function with zero first jet on the inner boundary.** Work on the closed annular region $W$ from $S$ through the seam to a round sphere just inside the strict cap. It carries a smooth real function $z$ with $dz\ne0$ everywhere. Take the first Cartesian coordinate of the graph projection, extended by the radial coordinates in the narrow cap collar where $r'_L<0$. This construction does not require a product structure from $S$ to the outer sphere.

Solve $\Delta_g v=0$ with values 0 on $S$ and 1 on the other boundary. Here $\Delta=\operatorname{div}\nabla$. We have $v>0$ off $S$ and $dv\ne0$ on $S$ by the strong maximum principle and Hopf lemma. For $\psi=e^{Dz}$ choose $D>0$ so large that $\Delta\psi=\psi(D\Delta z+D^2|dz|^2)>0$ on $W$. For small fixed $\delta>0$ put $w=v^2(1+\delta\psi)$. Then
$$
 \Delta w\ \ge\
 (1+\delta\psi)|dv|^2+
 v^2\left(\delta\Delta\psi-
       \frac{4\delta^2|d\psi|^2}{1+\delta\psi}\right).
$$
This follows by completing a square against the cross term $4\delta v\langle dv,d\psi\rangle$. The bracket is positive by compactness. Consequently $m_0=\min_W\Delta w>0$, including at critical points of $v$. Let $C=\max_W |K|_{\rm op}$ and choose $A>C^2/(4m_0)$. The function $f_0=e^{Aw}-1$ has $f_0=df_0=0$ on $S$ and
$$
 \Delta f_0-C|df_0|
 \ \ge\ A e^{Aw}\big(m_0+A|dw|^2-C|dw|\big)>0.
$$
Cut it off to zero before the outer boundary of $W$, starting the cutoff strictly inside the positive cap. Extend by zero to obtain $f$. The entire transition is a compact subset of the strict region.

**Making the inequality strict without changing the data.** For small $\epsilon>0$ set $u=1-\epsilon f>0$ and
$$
 g'=u^4g,\qquad K'=u^2K.
$$
The three-dimensional scalar curvature formula and the divergence transformation give
$$
 \mu'=u^{-4}(\mu-4u^{-1}\Delta u),\qquad
 j'=u^{-2}(j+4K(\nabla\log u,\cdot)).
$$
Indeed for $\pi=K-(\operatorname{tr} K)g$, $\pi'=u^2\pi$. With $\varphi=2\log u$, the extra terms inside the divergence bracket are $2\pi(\nabla\varphi,\cdot)-(\operatorname{tr}\pi)d\varphi=2K(\nabla\varphi,\cdot)$. Taking the **new** norm of the covector yields
$$
 u^4(\mu'-|j'|_{g'})
 \ge \mu-|j|_g+
      4\epsilon u^{-1}(\Delta f-|K|_{\rm op}|df|).
$$
This is strictly positive wherever the function was left equal to $f_0$. On the cutoff region strictness persists by compactness for sufficiently small $\epsilon$. The rest of the cap was unchanged. At $S$ the metric and its full first jet and the tensor $K$ are unchanged. This preserves $\gamma,h,K_T,Z$ and the induced spin lift. The new initial data cannot be induced in flat spacetime since the vacuum constraints fail.

One can also realize the strict data in a spacetime collar with strict DEC. In Gaussian time fix the spatial metric and first derivative $2K'$ at time zero. In the convention $8\pi T=G$, prescribe spatial components of $G$ at time zero as $j'\otimes j'/\mu'$. Together with the constraints this gives a positive dust tensor with timelike velocity, independently of the mixed-component sign convention. The free second derivative $B$ of the metric enters the spatial Einstein tensor by $(B-(\operatorname{tr}_{g'} B)g')/2$ plus lower terms. This map is invertible. Choose $B$ accordingly and use a smooth quadratic time extension, extending the spatial jets through the boundary if needed. Strict timelikeness on the compact bundle of normalized causal directions persists in a small collar. This argument specifies no matter evolution law.

### Boundary index

For the bounded graph the two ambient parallel spinors and the complementary compact graph argument in [the lemma](proof.md) give $i(0)=0$ and $\dim\ker F=2$. Reversing the normal changes $c,\Gamma,D,F,F_*$ to their negatives while leaving $\mathcal A$ unchanged. Thus the strict index on the opposite side is minus the **inclusive** index on the bounded side, namely $-2$. The inclusive index on the opposite side is zero. Ambient parallel spinors give two residual zeros in either orientation. This proves the remaining assertions.

### Rigidity versus spherical normalization

The inward-oriented unit-slope sphere has $k=-1$, $b=0$. Its Misner–Sharp mass is zero. Even restricting to spherically symmetric fillings, the static warped ball in [C, audit](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/audit.md) realizes this with strict DEC. Therefore no prescription both agrees with Misner–Sharp at every nonnegative spherical value on both sides and has positive mass for every strict filling. The construction above gives the analogous failure of the residual zero test on an entire nonspherical graph class. It also applies to any rule that erases the orientation and assigns zero to every such flat cut.
