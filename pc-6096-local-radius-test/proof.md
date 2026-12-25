# A one-input radius test and two strictly jammed binary disk laws

## 1. The condition

Use the spectral density of the **occupied indicator**, with Fourier kernel $\exp(-ik\cdot x)$ and inverse measure $dk/(2\pi)^d$. The question asks for a sufficient condition permitting disorder, and allows a nonhyperuniform example violating it in place of global necessity.

Here is a condition on the joint marked packing law. It is useful when the local alternatives and their dependence are specified. Let $\Lambda=B\mathbb Z^d$ have cell volume $V=|\det B|$. At each $z\in\mathbb Z^d$ put an independent identically distributed input $U_z$, possibly a vector. Use the same rule everywhere. A bounded list of balls assigned to $z$ is read from $U_{z+h}$ for $h$ in a fixed finite nonempty stencil $W$, with radii and offsets from $Bz$ uniformly bounded. Assignment need not coincide with geometric containment. Balls may cross cells and each is listed once. Assume nonoverlap almost surely. Translate the entire packing by an independent uniform cell shift. This gives statistical homogeneity. A finite number of independent variables at one site may be grouped as a single input.

**Local test.** Resample just $U_0$ independently. Require that almost surely
\[
 \sum_{z\in-W}\sum_{j\ {\rm assigned\ to}\ z}
                 (r_{zj}^{\rm new})^d
 =
 \sum_{z\in-W}\sum_{j\ {\rm assigned\ to}\ z}
                 (r_{zj}^{\rm old})^d .                       \tag{1}
\]
Each sum uses its own lists, so their lengths may change. This is a finite patch substitution test on radii, including their dependence. It mentions neither a large window nor a long wavelength. With finite alphabets of positive probabilities it suffices to check pairs of legal input patterns on $W-W$ differing only at zero.

**Theorem.** In this class (1) is equivalent to volume-fraction hyperuniformity. Let $D=|W|$, let $b_d$ be the unit ball volume and let $R$ be $b_d$ times the left side minus $b_d$ times the right side of (1). Then
\[
 \frac{\mathbb E R^2}{2DV}\ \le\
 \lim_{|k|\to0}\widetilde\chi_V(k)\
 \le\ \frac{\mathbb E R^2}{2V}.                              \tag{2}
\]
When (1) holds, the density is $O(|k|^2)$. Jamming is not needed for this implication. Sections 3–6 realize both alternatives among strictly jammed, saturated, disordered binary packings with triangular gaps and the **same** radius frequencies. The construction gives an explicit failure of the proposed triangular-gap heuristic.

## 2. Proof of the test

Let $Y_z(k)$ be the Fourier integral over the balls assigned to $z$, in coordinates relative to $Bz$ before the final shift. Thus $Y_z(0)=M_z=b_d\sum_j r_{zj}^d$. Write $\dot Y_z$ for $Y_z-\mathbb E Y_z$. Nonoverlap makes the sum of the ball indicators equal to the occupied indicator almost everywhere.

Near zero the centered spectral measure has a continuous density
\[
 S(k)=\frac1V\sum_{h\in W-W} e^{ik\cdot Bh}
                  \mathbb E[\dot Y_0(k)\overline{\dot Y_h(k)}]. \tag{3}
\]
Indeed, condition on the shift. The conditional mean is periodic and after centering has Fourier support on nonzero reciprocal vectors, separated from zero. The residual has zero conditional mean, so there is no cross term. To see (3), write $g_z$ for the sum of the relative indicators minus its expectation. Average the covariance at displacement $t$ over the shift. Summing over the first cell and integrating over that shift tiles space, giving
$V^{-1}\sum_h\int\mathbb E[g_0(y)g_h(y+t-Bh)]\,dy$.
Only overlapping stencils contribute. Fourier transformation gives (3) up to simultaneous conjugation, immaterial since the density is real. Bounded supports give analyticity and the real field gives evenness. In particular
\[
 V S(0)=\sum_h \operatorname{Cov}(M_0,M_h).
\]

For an auxiliary discrete torus of side $L$ put independent inputs on the torus and use the same local rule with wrapping. Take $L$ greater than four times the maximum sup norm of the offsets in $W$, plus two. Both the joint law of any overlapping pair of stencils and the law of a single resampling difference then match their infinite counterparts. The differences in $W-W$ embed injectively. For $T=\sum_{z}M_z$ on this torus,
$\operatorname{Var}T=L^d V S(0)$. No approximation of the spectrum by periodic diffraction is involved.

For each input $i$ let $P_i$ integrate out just that coordinate. Expand the identity as the product of $P_i+(I-P_i)$ to decompose $T$ into orthogonal components $T_A$, using $I-P_i$ precisely for $i\in A$. Different components are orthogonal by integrating an index in their symmetric difference. A term $M_z$ involves at most $D$ inputs, hence $T_A=0$ for $|A|>D$. For $T^{(i)}$ obtained by one independent resampling,
\[
 \sum_i\mathbb E(T-T^{(i)})^2
    =2\sum_i\|(I-P_i)T\|_2^2
    =2\sum_{A\ne\varnothing}|A|\|T_A\|_2^2 .
\]
The first equality conditions on the remaining coordinates. The left side is $L^d\mathbb E R^2$, and the unweighted sum on the right is $\operatorname{Var}T$. This gives (2) and the equivalence. When the constant term vanishes, evenness in (3) gives the quadratic bound.

## 3. A binary contact patch

We use Kennedy's known compact packing at ratio $c_5$ (Figure 5 and the accompanying seven-disc replacement). We give the geometry since separation and the permitted motions matter here.

Place unit disks at the triangular lattice generated by $e_1=(2,0)$ and $e_2=(1,\sqrt3)$. At selected sites, mutually more than 4 apart in Euclidean distance, replace one disk by seven of radius $r$, the smaller root of
\[
               3r^2-(4\sqrt3+2)r+3=0,\qquad 0.38610<r<0.38611.
\]
One center stays at the site. The other six lie at distance $2r$ in the directions bisecting successive unit-neighbor rays. They touch the central disk and consecutive ring neighbors. Each ring disk touches the two nearest unit neighbors since
$4+4r^2-4\sqrt3 r=(1+r)^2$.
All other first-shell centers are farther away, and later shells start at $2\sqrt3$. Each patch lies inside radius $3r<\sqrt3$, within its original neighbor hexagon. The hexagons have disjoint interiors. The six former triangular faces are replaced by six faces of each type $11r,1rr,rrr$, where the symbols denote radii. Thus all faces remain contact triangles.

**Saturation.** A proposed extra center is within $2/\sqrt3<1+r$ of an original lattice site by the triangular covering radius. If that site was retained this is impossible. At a replaced site let the distance be $t$. The central disk excludes $t<2r$. For $2r\le t\le2/\sqrt3$ some ring center is within angle $\pi/6$ of its direction, so its squared distance is at most
$t^2+4r^2-2\sqrt3 rt<4r^2$
since $r>1/3$. Thus even the smaller allowed disk does not fit. The triangles around every vertex also have angles less than $\pi$, ruling out individual rattlers.

Every replacement changes the area by the strictly positive amount
$\delta=\pi(7r^2-1)$. This is why the distribution of the replacements matters.

## 4. Strict jamming including finite motions

We use the translation-invariant definition of Klatt et al., Definition 1. In particular, the motion and packing must be jointly stationary in the indicated sense. We also prove the periodic test on every finite cover of periodic realizations and exclude motions supported on finite sets. Allowing arbitrary openings along a preferred infinite cut in infinite space would defeat strict jamming even for a triangular crystal.

**Local area calculation.** For an oriented face near its original shape, orientation is preserved and its area is a smooth function of the three lengths. The derivative in a length $\ell$ is $\ell\cot\theta/2$ for the opposite angle $\theta$, by the cosine law. Summing over the two faces adjacent to an edge gives a strictly positive coefficient for every edge. Indeed, $111,rrr,1rr$ are acute. The only possibly negative term comes from the angle opposite the unit-unit edge of $11r$. Its angle is less than $120$ degrees since $3(1+r)^2>4$. The other face is $111$, because replacements at the opposite vertices would be only $2\sqrt3$ apart. The two opposite angles sum to less than $\pi$, so the cotangents have positive sum.

There are finitely many local shapes. For all sufficiently small changes in contact lengths, integrate each face derivative along the straight interpolation of its three lengths. These lengths remain in the open triangle domain throughout. When paired by edge, the two integrated coefficients still sum to at least a common $c>0$. This is an interpolation in length coordinates only, so no intermediate realization assumption is needed. Every original contact length increment is nonnegative by nonoverlap.

**Area accounting.** In finite periodic cells sum the signed face areas. Their sum is the period area, by cancellation of internal edges, and is multiplied by $\det A$ under a period deformation $A$. With a fixed exterior the area inside a sufficiently remote boundary is unchanged. In either case the edge bound forces all increments to vanish for a small admissible motion.

For clarity we give the corresponding infinite argument. Write $V_0=2\sqrt3$ for the original lattice cell area. Its original sites can be recovered as precisely the unit centers and the small centers with six small neighbors and no large neighbor. Work as seen from a typical such site, hence with a stationary law under all original lattice shifts. Equivalently one can average a uniform lattice phase over a macrocell. To see the stationarity for motion marks as well, root at each recovered site in a large box and average. Rerooting by one lattice step permutes these roots apart from a boundary fraction tending to zero. This proves the shift identity for bounded tests and then for integrable marks by truncation.

Index the faces by original sites using a bounded translation-covariant assignment, for example assign each surviving elementary face by its lexicographically first site, and all faces of a replacement to the replaced site. Let the positions at fixed time be $Ax+u_x$, with bounded displacements as in the finite-motion definition. The expected sum of signed areas per original site is
\[
                              V_0\,\mathbb E\det A.            \tag{4}
\]
Here is a boundary proof. Start with an $L$ by $L$ parallelogram of elementary cells. In the original abstract triangular mesh take the two triangles in each cell. For any replacement hexagon whose six old triangles are all present, substitute its new faces. For a partially cut hexagon one can instead delete its old faces from the sum, creating at most a bounded number of boundary edges per affected site. This agrees with the site assignment up to $O(L)$ bounded terms. All internal edges cancel in the signed area formula. The original total area is $V_0 L^2+O(L)$. The images under $A$ alone multiply this by $\det A$. On each closed boundary the displacement changes this area by $O(L)$ in total: in the shoelace sum the terms linear in $u_i$ combine with the difference $A(x_{i+1}-x_{i-1})$ of neighboring positions, and the quadratic terms involve bounded displacements. There are $O(L)$ boundary edges of bounded original length. Dividing expectations by $L^2$ proves (4), also for random bounded $A$ correlated with the motion. At first order the same proof with velocities $Gx+v_x$ gives $V_0\mathbb E\operatorname{tr}G$ for the mean area rate. The boundary estimate then needs only integrable displacement velocities. Finite typical-particle mean speed gives this bound for sums over any bounded neighborhood of a typical original site by bounded multiplicity and finite intensity ratio. One may first restrict to invariant events $\|G\|\le m$ and then let $m$ increase.

In these mean sums the two incident derivatives can be paired exactly, by stationarity of the assignment or the same boundary estimate. For a first-order motion all contact rates are nonnegative and $\operatorname{tr}G\le0$. Thus every contact rate vanishes almost surely. Each triangle moves infinitesimally rigidly, and adjacent triangles share an edge, hence the velocity is one infinitesimal rigid motion. Its skew linear part must equal $G$: along recovered sites the difference times a vector of length proportional to $L$ equals a difference of stationary integrable velocities, bounded in mean independently of $L$. Divide by $L$ in two independent directions.

For finite motions, $A(0)=I,u(0)=0,\det A(t)\le1$ and the changes in $A$ and all $u_x$ have a common deterministic modulus of continuity. In particular the displacements are bounded on the time interval. At sufficiently small times, (4) and the integrated positive edge coefficients force zero mean length increment per site and hence equality on every edge almost surely. Propagation across adjacent oriented triangles gives a single rigid motion. Bounded displacements force its rotation to equal $A$. Relative edge changes from any already rigid time are uniformly small on a further time interval of fixed length, by the same modulus and bounded initial edge lengths. The area comparison with the original lengths thus repeats. Use a countable dense set of times including the subdivision endpoints and continuity to obtain the conclusion simultaneously. This proves strict jamming with the stated convention.

## 5. Two disordered laws with the same local marginals

Use original lattice coordinates $(i,j)$, meaning $ie_1+je_2$. Put one input at each macrocell origin $16z$, $z\in\mathbb Z^2$, with independent continuous uniform rank, random offset uniform in $\{-1,\ldots,17\}^2$, and fair coin. Declare a cell mobile if its rank is the smallest among itself and its eight nearest cells in the sup norm. This has probability $p=1/9$ and adjacent cells cannot both be mobile. All offsets below are relative to the macrocell origin.

- In a mobile cell both laws select exactly the random offset for replacement.
- In a nonmobile cell use the two anchors $(6,8)$ and $(10,8)$. Law H selects one of them by the coin. Law F selects both or neither by the coin.

Finally use a uniform common shift in the macrocell of area $V=256V_0$. For the coding of Section 1 each original site is owned by its containing half-open macrocell. Test all nearby possible selectors when assigning its disks. Mobile replacements may cross ownership boundaries, but the dependence is still on a fixed finite stencil.

The minimum spacing required in Section 3 holds. The two anchors in a cell are eight physical units apart. For neighbors at least one choice is anchored, giving a lattice coordinate difference of at least five. For non-neighbors one difference is at least $32-18=14$. The squared physical norm is $4(i^2+ij+j^2)\ge3\max(i^2,j^2)$.

At each original site the probability of replacement is identical in H and F, even given all ranks. Every site can be replaced with positive probability. Each source cell produces one replacement on average. Thus the limiting number ratio of unit to small disks is $255:7$ in both laws, by the finite dependence of the inputs to the local rule. The mean area fraction is $(256\pi+\delta)/V$ in both. The laws have the same single-face frequencies as well, since each isolated replacement makes the same changes to face counts.

The fixed-orientation laws are translation ergodic: an event invariant under all translations first has conditional probability zero or one at each fixed phase by ergodicity of the iid lattice inputs, then is constant in phase by uniform translation. There is genuine extensive disorder. Conditional on the ranks, a positive density of independent nonmobile coins is readable at their anchors given the grid. No other selector can reach those anchors. The packings are almost surely aperiodic: a period must translate the recovered lattice to itself. For any nonzero such translation one may take a sufficiently large multiple, preserving macrocell offsets and separating input neighborhoods. Infinitely many disjoint pairs of such anchors have independent, nondegenerate replacement statuses. The probability they agree on all pairs is zero. The countable union over possible periods is null.

The examples retain lattice order in their possible positions. We do not identify them with maximally random jammed ensembles, nor require absence of Bragg peaks away from zero. It is the packing itself, including which original large disks survive and the resulting contact network, that is disordered.

## 6. Spectra and the failure when (1) is dropped

Under H every source cell contributes exactly one replacement, so any finite input change has zero total area change. This is still true in the geometric ownership convention since the net change sums over all affected owners. Under F changing just a nonmobile coin changes the area by $2\delta$ in absolute value. Thus the two outcomes follow already from (2).

We compute the separation explicitly. The indicator is the periodic unit packing plus translates of a signed patch (the seven new disks minus the removed one). Let $J(k)$ be its transform, so $J(0)=\delta$. The patch is centrally symmetric. Assign these signed differences to their source cells. Formula (3) applies by linearity, with the deterministic lattice absent from the diffuse part. At zero the replacement count under F has conditional mean one given all ranks and the counts are then independent. Its variance is $1-p$ and all nontrivial intercell count covariances vanish. Therefore
\[
 S_F(k)=\frac{8\delta^2}{9V}+O(|k|^2).
\]
Under H let $X_z$ be the physical vector to the selected center from the macrocell origin. Its conditional mean given all ranks is always $8(e_1+e_2)$. Distinct offsets have zero cross covariance by conditional independence. The first order of the centered phase $\exp(-ik\cdot X_z)$ is $-i k\cdot(X_z-\mathbb E X_z)$. Thus only the on-site covariance contributes to second order. The uniform integer coordinate has variance $30$, while the two anchors differ from their mean by $\pm 2e_1$. Analytic evenness gives
\[
 S_H(k)=\frac{\delta^2}{V}
 \left[\frac{30}{9}\big((k\cdot e_1)^2+(k\cdot e_2)^2\big)
       +\frac{32}{9}(k\cdot e_1)^2\right]+O(|k|^4).
\]
The quadratic form is positive definite. These are occupied-volume spectra. The contrast does not rely on substituting center counts for volume.

The criterion is local and exact within the indicated finite-input class. The negative example fulfills the alternative requested in the question without asserting necessity for arbitrary long-range dependent laws.

## References and scope

- [Physics Commons PC-6096](https://openrsi.foundation/openrsi-physics/commons/p/PC-006096/) asks for a sufficient condition with a negative test when it is removed. It does not require a classification of all disordered packing laws.
- [T. Kennedy, compact binary packings](https://arxiv.org/abs/math/0407145), Table 1, Figure 5 and the discussion of $c_5$, gives the seven-disk geometry used here. See also [Fernique, Hashemi and Sizova](https://arxiv.org/abs/1810.02231) for context on compact packings. No claim is made to a new packing motif.
- [Klatt, Acuaviva, Rozas García and Torquato](https://arxiv.org/abs/2612.32237), particularly Definition 1, specify infinite-volume strict jamming and give nonhyperuniform examples for identical spheres. [D. Lin](https://zenodo.org/records/24435324/files/strict-jamming-and-number-fluctuations.pdf) also treats number fluctuations for equal spheres. The contrasting examples here have two radii in the plane and fully triangulated contacts.
- [Kim and Torquato](https://arxiv.org/abs/1901.06037) give the equal-cell-fraction construction. [Flimmel and Lotz](https://arxiv.org/abs/2611.20213) study marked lattice spectra and already compare independent and balanced counts. [Janson](https://arxiv.org/abs/1312.1563) studies zero long-run variance in one dimension. The resampling comparison here addresses overlapping finite stencils in arbitrary dimension and the occupied volume, including cases where a single cell has variable assigned mass. We use standard product-space orthogonality. We do not claim that assigning fixed counts to blocks or taking a spectral covariance sum is new.
- [Atkinson et al.](https://arxiv.org/abs/1606.05227), [Ozawa et al.](https://arxiv.org/abs/1705.10156), [Bolton-Lum et al.](https://arxiv.org/abs/2404.07492), [Maher and Torquato](https://arxiv.org/abs/2412.10883) and [Torquato's review](https://doi.org/10.1016/j.physrep.2018.03.001) motivate the distinction between jamming and volume hyperuniformity. No conclusion is drawn about those specific simulation protocols or their exponents.
