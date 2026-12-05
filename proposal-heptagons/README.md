# Independent audit of Marshall’s unrestricted regular-heptagon packing claim

Lee Marshall’s release of 23 November 2026 claims the unrestricted upper bound for congruent regular heptagons in the plane. The requested replays concern three main-sweep slices. We also used two further whole slices to check the ordinary and obtuse rules. [Zenodo v1.0.1](https://doi.org/10.5281/zenodo.24451168) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/96#issuecomment-7426502236)

The [coverage counts](receipts/coverage.json) group the first two slice-38 segments and the six terminal shards into one rooted tree, and report the two chart-bearing trees separately. The [numeric sweep log](receipts/sweep-progress.jsonl) gives the observed node dispositions, frontier sizes and elapsed time for each component run, including the pilot and its continuation. The [per-box endpoint and chart-index files](boxes/) can be checked directly against the archived inputs. After extracting the release, these commands verify the published evidence without regenerating the sweep. Each chart check prints the uncompressed digests and the number of verified removals.

```sh
python check_coverage.py "$RELEASE" receipts
python check_chart_domain.py "$RELEASE"
python check_tube.py "$RELEASE"
python crosscheck_tube.py "$RELEASE"
python check_transfers.py "$RELEASE"
python check_chart_tape.py "$RELEASE" boxes/39g.chart.gz receipts/39g.json --use-ids boxes/39g.ids.gz
python check_chart_tape.py "$RELEASE" boxes/39h.chart.gz receipts/39h.json --use-ids boxes/39h.ids.gz
```

Set `RELEASE` to the extracted directory containing `src/` and `runs/`. The SHA-256 of the ZIP is `53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c`. The [redacted run log](trajectory.jsonl) records the commands, starting and finishing times, and output digests from the final local checks. The audit used Python 3.12.14, NumPy 2.3.5, SymPy 1.14.0 and python-flint 0.9.0 on arm64 macOS. To regenerate the evidence, use a fresh output prefix for each chart replay. The original bound routines and the longest-coordinate dyadic splits run on the original six-dimensional root intervals.

```sh
python check_windows.py release.zip
python replay_main.py "$RELEASE" 38a out/38a
python replay_main.py "$RELEASE" 38b out/38b
for i in 0 1 2 3 4 5; do python replay_main.py "$RELEASE" "38s$i" "out/38s$i"; done
python replay_main.py "$RELEASE" 39g out/39g
python replay_main.py "$RELEASE" 39h out/39h
python check_chart_tape.py "$RELEASE" out/39g.chart.gz out/39g.json --write-ids out/39g.ids.gz
python check_chart_tape.py "$RELEASE" out/39h.chart.gz out/39h.json --write-ids out/39h.ids.gz
```

For slice 38 the program stops after the same number of processed nodes as the deposition. Stage 38a starts from the root. Stage 38b starts at Marshall’s first open stack. Both comparisons check every binary64 endpoint and compare the order of the entire stack with the corresponding deposited file. Our run of 38a saved an intermediate stack after 586,973 tested boxes. To reproduce that intermediate file, pass `--pilot-stop 586973` to a fresh 38a replay. To resume from that file, use a different output prefix and pass `--pilot-input <saved.open.npy> --processed-before 586973`. The one-command 38a replay above covers both portions. Each of the six final shards runs to exhaustion. The program verifies that their initial boxes, including multiplicities, partition the second frontier.

For slices 39g and 39h the recorder runs each slice from the root. It records the boxes discarded by the chart rule after the geometric infeasibility test. The tape is a gzip stream of six ordered endpoint pairs per box, little-endian IEEE binary64, without a header. Chart identifiers are zero-based positions in the original order of the 1,530 successful entries of `charts_w030c.json`. The separate identifier stream has one little-endian unsigned 16-bit integer per record. Together the two streams give the full input and a chart witness for every removal. The verifier checks both the tree node counts and the number of exclusions. Its report includes the SHA-256 of each uncompressed stream. The combined witness digest uses each 96-byte endpoint record followed by its zero-based index encoded as a little-endian unsigned 32-bit integer. The compressed file digests identify the files deposited here. The uncompressed digests allow comparisons across compression dates and names.

### Additional control roots and recorded sweep coverage

We also reran ordinary main slice 6 (orientation 0.12 to 0.14) and obtuse-mode slice 31 (0.62 to 0.64) from their original inputs. Both closed, with 466,847 and 446,885 processed nodes respectively. The two runs match every deposited disposition count. These controls include the ordinary geometric, Taylor and dual pruning and the bilinear obtuse transfer. [Main control](receipts/control-main.json) · [Obtuse control](receipts/control-obt.json)

```sh
python replay_controls.py "$RELEASE" main out/control-main.json
python replay_controls.py "$RELEASE" obt out/control-obt.json
```

The [complete root index](receipts/coverage.json) identifies one closed-tree record per deposited direction interval. Of 99 roots, 91 have a complete first-release run, six use the deposited rp1 reruns, one uses the author's local rerun of main slice 5, and main slice 38 combines the independently replayed segments above. The complete records contain 129,794,197 nodes when each root is counted once. Our from-root computations directly cover five disjoint roots. The index validates the recorded coverage and integer counts on the remaining roots.

### Independent chart test

In the coordinates of the release the canonical points are $P_0=(0,0)$, $P_1=(d,0)$ and $P_2=(x,y)$. Translate by $-P_1$ and rotate through $-t_1-4\pi/7$. Relabel the centers in the order $P_1,P_2,P_0$. The angles use the $2\pi/7$ rotational symmetry of each heptagon. Kuperberg’s marked reference triangle is reconstructed from the regular heptagon by solving two linear equations for the endpoints of its horizontal half-length chord. The program uses Arb for this reconstruction and for the entire interval map.

Each of the five contact gaps is bounded in two coordinates. In the chart frame the signed gap is the outward edge normal dotted with the displacement of the opposing vertex, minus the apothem. In the original frame, let $X_i,X_j$ and $t_i,t_j$ be the centers and angles in relabelled order, $m$ the vertex index, $k$ the edge index and $n(u)=(\cos u,\sin u)$. The same gap is

$$
n\big(t_i+(2k+5)\pi/7\big)\cdot(X_j-X_i)+\cos\big(t_j-t_i+(2m-2k-1)\pi/7\big)-\cos(\pi/7).
$$

The two-vertex rotation accounts for the extra $4\pi/7$ in the normal. The smaller of the two rigorous upper bounds still encloses the true gap. The comparison to $\eta$ uses no numerical allowance.

The first five Jacobian rows are obtained by differentiating those contacts at each exact dyadic chart center. The final row is the null vector of the central contact Jacobian with its second component normalized to one. Every derivative is tested against the widened exported matrix endpoints. For each canonical box, one chart must satisfy the five upper bounds $g_i\le\eta$, the five two-sided bounds $|(J_c(z-z_c))_i|\le\rho$ and the last-row bound $|(J_c(z-z_c))_6|\le\eta$. All eleven tests use the nominal thresholds. The separate widened-window argument in `check_windows.py` permits an additional $10^{-15}$ in the chart coordinates. Floating-point chart ordering is a search heuristic. If direct evaluation is too wide, the verifier can bisect a canonical interval at an interior dyadic point. Every closed child must pass in the same chart. A successful result therefore supplies one chart for the entire box.

### Short edges and local stability

The chart geometries also satisfy the short-edge condition used in the transfer argument. For each chart the verifier encloses $J_c^{-1}$ by Arb inversion. On $|J_c(z-z_c)|_\infty\le R_c=\rho_c(1+4\cdot10^{-10})$, displacement in coordinate $i$ is bounded by $R_c\sum_j|(J_c^{-1})_{ij}|$. Over all 1,530 enlarged cubes, the maximum of these upper bounds is below $0.000817$. Direct interval bounds on each pair of centers give a longest edge below $1.920384$, and every vertex dot product is above $1.6460$. Thus all three angles are acute throughout every enlarged chart. An obtuse neighbor would need an opposite shared edge longer than $2\sqrt2\,u>2.548$ and cannot charge such a triangle. [Domain certificate](receipts/chart-domains.json)

### Independent local stability certificate

For every nonoverlapping marked triangle in one of the stated chart regions, the adjusted triangle area $b$ satisfies

$$
b(z)-a_*\ \ge\ \frac{17}{1000}\sum_{k=1}^5g_k(z)+\frac{47}{1000}(v\cdot z)^2 .
$$

Here $g_k$ are the signed contact gaps, $v$ is the central flex with second component one, and $a_*$ is the area of the marked double-lattice triangle. The input data for this calculation are the chart centers and radii, the nominal target windows, and the released transfer coefficients. The verifier derives fresh bounds on all 1,530 chart domains and all 1,529 transitions. [Independent implementation](check_tube.py) · [192-bit certificate](receipts/tube.json)

For a directed edge with length $r$, direction $\psi$ and endpoint orientations $t_i,t_j$, put $a=t_i-\psi$ and $b_e=t_j-\psi$. Marshall’s transfer is the four-term symmetrization of a Chebyshev/trigonometric polynomial. For a single angular product $p(a)q(b_e)$ write $n_p,n_q$ for its two harmonic orders. Products with equal parity vanish. Products of one sine and one even factor reduce to $2[p(a)q(b_e)-(-1)^{n_p+n_q}q(a)p(b_e)]$. Applying the product-to-sum identities leaves twenty terms $cT_k(x(r))\sin(7ma+7nb_e)$, including the exact adjustment to coefficient 9. Differentiating the adjusted area along $v$ at the reference triangle gives the coefficient correction in the release’s sweep interval $[-1.1684855,-1.1684853]\,10^{-12}$. The sensitivity to that coefficient lies between $-29.459$ and $-29.458$, so the correcting value is uniquely defined. At the reference all edge transfers vanish by the reversing or reflection symmetries. The five central contact identities and the reference area identity are verified by polynomial division in $\mathbb Q[u]/(8u^3-4u^2-4u+1)$ with $u=\cos(\pi/7)$.

Write $\Phi(z)=(g_1,\ldots,g_5,v\cdot z)$ and $M_c=D\Phi(z_c)^{-1}$. On closed panels in $\zeta=D\Phi(z_c)(z-z_c)$ space, the code bounds all thirty unused half-plane distances, the contact derivatives, and the first and second Cartesian derivatives of the edge sum. For an edge displacement $D=(X,Y)$ along a fixed direction $V$, the identities used are $r'=D\cdot V/r$, $\psi'=\det(D,V)/r^2$, $r''=r(\psi')^2$ and $\psi''=-2r'\psi'/r$. For a contact with normal $n_i$, write $g=n_i\cdot D+\cos(\theta_j-\theta_i+\alpha)-u$. Its second directional derivative is

$$
-(\theta_i')^2n_i\cdot D + 2\theta_i' n_i^\perp\cdot D'
-(\theta_j'-\theta_i')^2\cos(\theta_j-\theta_i+\alpha).
$$

Define $w=D\Phi^{-T}\nabla b$ and $\xi=D\Phi^{-1}e_6$. Differentiation of $\Phi(\gamma(s))=(0,s)$ yields $\beta''=D^2 b[\xi,\xi]-\sum_{k=1}^5w_kD^2g_k[\xi,\xi]$ for $\beta=b\circ\gamma$. The program uses the preconditioned matrix $I+(D\Phi(z)-D\Phi(z_c))M_c$ in both linear solves. Over 12,240 closed panels its contraction bound is below $0.031$. All unused half-plane gaps are below $-0.159$, so admissibility implies $g_k\ge0$. Each $w_k$ is greater than $0.017$ and the curvature lower bound exceeds $0.094$. The exact dyadic panel volumes sum to one full cube for each chart. As a separate comparison, at ten perturbed chart centers and ten directions per center, the first and second derivatives from the analytic formulas agreed with direct Taylor-series evaluation of the deposited transfer and five contacts in 1,200 interval comparisons with discrepancy below $10^{-48}$. [Comparison](crosscheck_tube.py)

For $R_c=\rho_c(1+4\cdot10^{-10})$, the locally computed $q_c$ and center offset $o_c=\|g(z_c)\|_\infty$ satisfy $\eta_c+\max(o_c,10^{-15})<(1-q_c)R_c$. Banach contraction in the closed $\zeta$-cube supplies a unique inverse for $(t g(z),v\cdot z)$ throughout $0\le t\le1$. At the parameter of an adjacent center the new inverse point falls strictly inside the preceding cube. The largest certified ratio of that displacement to the preceding radius is below $0.875$, and the center lies within the preceding parameter window. The two local inverses agree there by uniqueness, then on their connected overlap by local invertibility and continuity. Successive overlapping windows on both sides give a single contact curve through the reference triangle.

The adjusted area at the reference is exactly the ordinary area. Write $h=\pi/7$. Reversing an oriented edge acts by $R(a,b)=(b+h,a+h)$, and reflecting both angles acts by $S(a,b)=(-a,-b)$ modulo $2h$. The four-term formula is $f=g-g\circ R+g\circ SR-g\circ S$, where $R,S$ are commuting involutions. It follows that $f\circ R=f\circ S=-f$ and $f\circ SR=f$. The horizontal reference edge has $(a,b)=(0,0)$ and is fixed by $S$. On each sloping edge $b=a+h$ modulo $2h$, so $R$ fixes it. All three transfers vanish separately. The identity $f\circ SR=f$ also shows that reflection followed by restoring the counterclockwise face order preserves the face sum. This justifies using reflected chart markings in the periodic statement below.

Integration in $t$ gives the first term of the stability bound. At $s=0$ the central contact identities give $\gamma(0)=0$ and the coefficient correction gives $\beta'(0)=0$. Integrating $\beta''>0.094$ on either side of zero gives $\beta(s)-a_*\ge0.047s^2$. Equality in the displayed stability estimate at area $a_*$ forces both $g(z)=0$ and $s=0$, hence the central marked triangle. The estimate is local to the verified chart set.

The same proof bounds displacement from the reference. Use the maximum norm on the six chart-frame coordinates (center displacements in circumradius-one units, orientation displacements in radians). Put $x=\max_k g_k(z)$ and $y=|v\cdot z|$. Along the fixed-parameter path, $\|z-\gamma(s)\|_\infty\le Gx$ where $G=\max_c\|M_c\|_\infty/(1-q_c)<14.039$. Along the glued contact curve $\|\gamma(s)-\gamma(0)\|_\infty\le Vy$ where $V=\sup\|D\Phi^{-1}e_6\|_\infty<0.5004$. The certificate bounds the actual maximum chart gap $E=\max_c\eta_c<0.000058569$. Since $x^2\le E\sum_k g_k$, weighted Cauchy–Schwarz gives

$$
\|z\|_\infty^2\le
\left(\frac{G^2 E}{0.017}+\frac{V^2}{0.047}\right)
\left(0.017\sum_k g_k+0.047y^2\right).
$$

Using the full interval bounds on $G,E,V$, the verifier proves $b(z)-a_*\ge0.166\|z\|_\infty^2$ throughout the feasible chart regions.

### Periodic packings with every triangle in the verified charts

Consider a doubly periodic packing with a periodic, face-to-face triangulation of its centers. Assume every face can be carried, with its three oriented heptagons, to a feasible chart region as above. Let $Q$ be a period cell, $N$ its number of heptagons, $A$ the heptagon area, $\rho_P=NA/|Q|$ and $\delta=A/(2a_*)$. The following quantitative estimate holds for any period size:

$$
|Q|(1-\rho_P/\delta)\ \ge\
\frac{17}{1000}\sum_{T,k} g_k(T)+\frac{47}{1000}\sum_T s_T^2 .
$$

The sums run over triangle orbits with one chosen certified marking per face. The torus contains $2N$ faces by angle summation. Oppositely directed copies of an edge contribute opposite transfers, hence $\sum_T b(T)=|Q|$. The inequality follows by summing the local theorem. The displacement form also gives $|Q|(1-\rho_P/\delta)\ge0.166\sum_T\|z_T\|_\infty^2$. In particular, equality of the packing density with $\delta$ forces every marked face to be congruent to the reference triangle. This conclusion uses only the independently verified chart domains.

There is also a direct reconstruction of the entire equality packing from one such face. Write its centers as $O=(0,0)$, $P=(d,0)$ and $B=(p,q)$ with $0<p<d$, $q>0$. Their orientations are $0,0,\pi/7$ modulo $2\pi/7$. The three sides are distinct, $|PB|<|OP|<|OB|$. Across a given side, an unlabelled congruent triangle in the opposite half-plane has only two possible placements: reflection in the edge line, fixing its endpoints, or the half-turn about its midpoint, interchanging them. These are the unique isometries with those endpoint assignments on the opposite side.

Across $OP$ the half-turn would rotate an orientation-zero heptagon through $\pi$, which is distinct modulo $2\pi/7$. Reflection in $OP$ preserves both polygons. Across each sloping edge the half-turn exchanges the two required orientations. A reflection fixing the endpoint with orientation zero would need $\sin(7\psi)=0$ for edge direction $\psi$. The verified absolute sines exceed $0.950$ and $0.662$ respectively. Thus each adjacent marked triangle has one possible placement. [Edge geometry certificate](receipts/tube.json)

The three neighbor isometries are $S(x,y)=(x,-y)$, $H_0(X)=B-X$, and $H_1(X)=P+B-X$. The connected triangle tiling is the orbit of the reference face under these generators: each adjacent face is forced, and each of the three neighbors exists across a complete edge. The products $H_1H_0$ and $H_0(SH_0S)$ give translations by $P$ and $V=(0,2q)$. For $\Lambda=\mathbb Z P+\mathbb Z V$, the generators preserve $\Lambda\cup(B+\Lambda)$, with orientation zero on $\Lambda$ and $\pi/7$ on $B+\Lambda$. The translations and $H_0$ produce every center in those two cosets. This identifies the equality packing, up to a Euclidean isometry, as the Kuperberg double lattice.

Kallus and Kusner previously established strong local optimality of the regular-heptagon double lattice. The estimate here gives explicit constants for Marshall’s finite collection of chart domains and an equality reconstruction for the specified class of triangulated periodic packings. Allowing periodic packings with arbitrary face shapes still requires control outside these domains. [Kallus and Kusner, Theorem 3.2](https://doi.org/10.1007/s00454-016-9792-4)

### Sharp lower bound on the longest center distance for three heptagons

For three regular heptagons of unit circumradius with pairwise disjoint interiors, the smallest possible diameter of their three centers is exactly
$$
d_* = \cos(\pi/7)+\cos(2\pi/21)=1.856541673688559859\ldots .
$$
This strengthens the positive margin above twice the apothem used in Lemma 1.2 of Marshall's draft. Every longest-edge search box strictly below $d_*$ is empty of feasible triples. The archived sweeps above still use their original domain.

Write $h=\pi/7$, $u=\cos h$ and let $t_i$ be a vertex direction modulo $2h$. Denote the circular distance between $t_i$ and $t_j$ on this period by $\alpha_{ij}\in[0,h]$. For these fixed orientations the centered Minkowski difference of the two heptagons has all its supporting side lines at distance $u+\cos\alpha_{ij}$ from the origin. Indeed, every side normal comes from the first heptagon or the negative of the second. A side normal of the first has direction $t_i+h$ modulo $2h$. Its own support is $u$. The opposite direction is $t_i$ modulo $2h$ because $\pi=7h$, so the support of the other polygon in the opposite direction is $\cos\alpha_{ij}$. Exchanging the two polygons gives the same sum on the other side normals. These normals exhaust the sides of the difference polygon, since a side of a Minkowski sum must have a supporting segment in at least one summand. The difference therefore contains the centered disk of that radius. Disjoint interiors require the translation between centers to lie outside the interior of the difference, which gives $|C_i-C_j|\ge u+\cos\alpha_{ij}$.

The three cyclic gaps between the orientation classes sum to $2h$, so some pair has $\alpha_{ij}\le 2h/3$. This proves the diameter lower bound. In the equality case every pair must have $\alpha_{ij}\ge2h/3$. Consequently all three orientation gaps equal $2h/3$, and all three center distances equal $d_*$.

For attainment, take an equilateral center triangle of side $d_*$, with directed edges at $\psi_i=2\pi i/3$, $i=0,1,2$. Orient polygon $i$ by $t_i=\psi_i-h$. Its outgoing side supports at distance $u$; its successor supports in the opposing direction at distance $\cos(2h/3)$ since the nearest vertex direction differs by $2\pi/21$. Each pair thus lies in opposite closed half-planes. The opposing vertex meets the interior of the side since its tangential offset $\sin(2h/3)$ is less than the half-side $\sin h$. In fact the triple attaining the bound is unique up to Euclidean isometry and permutation. In an equality triple the center difference lies on the boundary of the difference polygon and on its inscribed circle. It must be the perpendicular foot on a supporting side. Each center segment must therefore be normal to a heptagon side at one of its ends. The two segments incident to one center make an angle of $\pi/3$, which is no multiple of $2\pi/7$. One heptagon can supply a side for at most one pair. All three pairs need a side, so each heptagon supplies exactly one. Direct each edge from the particle supplying that side. The three arrows form a cycle. Its sense fixes all three orientations modulo $2\pi/7$, and reflection interchanges the senses. The coverage program checks all 42 vertex projections and all eight side assignments using rational turns. [Construction and interval value](receipts/coverage.json) · [Marshall, Lemma 1.2](https://doi.org/10.5281/zenodo.24451168)

### Rectangular sweep coordinates

In an admissible Delaunay face with circumradius at most two, use a longest center edge as the base of length $d$, put its ends at $(0,0)$ and $(d,0)$, and take the apex $(x,y)$ with $y>0$ and $x\le d/2$ using a reflection and relabelling when needed. Both base angles are acute because the apex angle is a largest angle, so $0\le x\le d/2\le2$. If the other side lengths are $a,b$, then $a,b\ge2u$ by the inscribed disks and $d\le4$ by the circumradius bound. As $b^2=(d-x)^2+y^2\le d^2$, one obtains $y\le\sqrt3\,d/2$. The area and circumradius formulas give $y=ab/(2R)\ge u^2$. If the apex angle is nonobtuse, its vertex dot product gives $y^2\ge x(d-x)\ge x^2$ and the shorter leg gives $x^2+y^2\ge4u^2$, hence $y\ge\sqrt2 u$. An obtuse apex forces $d>2\sqrt2\,u$ by the cosine rule. These inequalities put the short-edge and long-edge branches inside their respective radial and height limits. The coverage program separately checks all actual angular endpoints in the deposited root files.

### Reference area and sweep target

Write $u=\cos(\pi/7)$ and $s_7=\sin(\pi/7)$. The identity $T_7(u)+1=(u+1)(8u^3-4u^2-4u+1)^2$ gives $p(u)=8u^3-4u^2-4u+1=0$. The three consecutive vertices used for the horizontal chord have coordinates $(T_{2j}(u),s_7 U_{2j-1}(u))$ for $j=1,2,3$. Equate the heights of the two interpolated chord endpoints on the consecutive edges, and require their horizontal separation to be $(1+u)/2$. On dividing the height equation by $s_7$ and reducing the two-by-two determinant modulo $p$, one obtains $D=-4u^2+4u+1$. The chord height is $s_7Y/D$ with $Y=(24u^2+4u-13)/4$. Both $D$ and $Y$ are positive for $0.90<u<0.91$. The reference triangle therefore has area $(1+u)s_7Y/D$. The heptagon has area $7u s_7$.

For the proposed double-lattice density $\delta=2(-111+492u-356u^2)/97$, the polynomial identity

$$
7uD-2(1+u)Y\delta=p(u)(1068u^2+304u-1443)/97
$$

gives the exact area ratio. Using 192-bit Arb, the actual binary64 threshold passed to the sweep exceeds the critical area $7u s_7/(2\delta)$ by a value strictly between $1.52817\times10^{-16}$ and $1.52818\times10^{-16}$. The tape verifier checks the sign directly.

### Edge transfers and finite-window boundary cost

The absolute value of the trigonometric edge transfer on $2u\le r\le4$ is at most four times the sum of the absolute input coefficients, including the stationarity correction. This gives $F_{\max}<0.2436$. All 630 binary64 nodes of the obtuse transfer table are in $[0,0.2335)$; bilinear interpolation is a convex combination of the corners. The first radial row and the final angular column vanish, so the prescribed zero extensions are continuous. For a Delaunay edge, at most one triangle is obtuse opposite that edge since the opposite angles sum to at most $\pi$. The directed trigonometric transfers cancel on internal edges under reversal, and each obtuse transfer passes once between the two incident triangles. Thus the absolute boundary contribution per edge is bounded by $K=0.4771$. [Exact input and interpolation checks](check_transfers.py) · [Receipt](receipts/transfers.json)

For binary64 evaluation of the bilinear term, set $e=2^{-51}$, a uniform absolute rounding allowance for basic operations of magnitude at most four. Each grid width $h$ exceeds $1/25$. On a valid intersecting cell the numerator $n$ of a normalized corner lies in $[0,h]$. The error of $(n+\Delta_n)/(h+\Delta_h)$ followed by division rounding is at most $2e/(h-e)+e<52e$. Clipping to $[0,1]$ preserves the bound. The exact bilinear interpolant is $1/4$-Lipschitz in each normalized coordinate because the node values lie in $[0,1/4]$. For fixed computed coordinates, forming one weighted term uses at most two rounded complements, one weight multiplication and a multiplication by a node. Each term has error below $2e$. Adding four such terms makes the evaluation error less than $16e$. The total corner error is below $42e$. A bilinear function attains its extrema on a rectangular cell intersection at its four corners. The released $10^{-12}$ outward padding leaves more than $9\cdot10^{-13}$ after evaluating an extremum and allowing five additional rounding errors. Unused or empty edge queries return exact zero, and clipping a lower bound to zero preserves it by nonnegativity. The code also compares 1,160 extrema from the deposited evaluator with exact rational corner extrema on a specific subrectangle in each of the 580 cells.

### Passage to upper density in disks

The proposal uses observation disks. Here is a direct disk version of the finite-square argument in §5 of the deposited draft. Assume the local adjusted-area bound $b^*(T)\ge a_*$ for every eligible triangle. The preceding edge argument gives cancellation across shared edges with $K=0.4771$. Put $a_*=A/(2\delta)$, where $A$ is the heptagon area. In a saturated packing the centers are $2u$ apart and every open disk of radius $2$ contains a center. A packing can be extended to a saturated one by inclusion, increasing its covered area in every disk.

For a closed disk $B_R(p)$, $R\ge1$, set $L=R+5$. Triangulate the centers in $B_{L+20}(p)$ by a finite Delaunay triangulation. Every point of $B_{L+8}(p)$ is interior to their convex hull. A separating line otherwise leaves an empty radius-$2$ disk centered $2.5$ outward from the point, still within $B_{L+20}(p)$. Every triangle meeting $B_{L+4}(p)$ has circumradius less than $2$. If its empty circumdisk had radius at least $2$, it would contain an open radius-$2$ disk centered at most $2$ from the intersection point. Saturation supplies a center in that disk. Thus those triangles have diameter less than $4$ and their edges have two incident triangles.

Let $F$ contain the triangles entirely inside $B_L(p)$ and let $N(t)$ count centers in $B_t(p)$. The full star of each center in $B_{L-4}(p)$ lies in $F$. Summing its angles gives $2N(L-4)\le |F|$. Endpoints of a boundary edge of $F$ lie within $4$ of the outside of $B_L(p)$. The disjoint open radius-$u$ disks about these endpoints belong to the annulus with radii $L-4-u$ and $L+u$. Each endpoint has at most $29$ participating neighbors by the area bound $(4+u)^2/u^2-1<29$. Hence there are at most $29(4+2u)(2L-4)/u^2$ boundary edges. A heptagon meeting $B_R(p)$ has its center in $B_{R+1}(p)=B_{L-4}(p)$. Summing the local adjusted-area estimate and canceling all internal transfers now gives

$$
\frac{\operatorname{area}(\text{packing}\cap B_R(p))}{\pi R^2}
\le\delta\left[\frac{L^2}{R^2}+
\frac{29K(4+2u)(2L-4)}{\pi u^2 R^2}\right].
$$

The right-hand side is $\delta+O(1/R)$ uniformly in $p$. This proves the passage to the disk limsup once the local premises are established. The recorded sweeps reuse the deposited interval routines for non-chart geometric and Taylor bounds. The other main-sweep regions, the obtuse sweep and the global geometric reduction still require their own review.
