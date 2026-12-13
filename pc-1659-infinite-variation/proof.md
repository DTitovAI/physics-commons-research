# An invariant infinite-variation extension by identity viscosity

**PC-1659. Denis Titov, Independent researcher. Proposed answer to the existence question.**

## 1. Statement

Let $f$ be smooth near a state $u_*$ in $\mathbb R^n$ and let $Df$ be strictly hyperbolic there. Consider on the line

$$
 u_t+f(u)_x=\epsilon u_{xx}.                                  \tag{1}
$$

**Theorem.** In any sufficiently small neighborhood of $u_*$ there is a local-in-state small-BV semigroup domain $\mathcal D$ for (1) and an invariant extension $\mathcal E\supset\mathcal D$ with the following properties.

1. $\mathcal D$ contains all profiles sufficiently close in state with sufficiently small total variation. The extension includes a compact, continuously parametrized family of continuous initial profiles, containing infinitely many independent choices of amplitudes. It contains profiles with **infinite variation on a compact interval**, even compact perturbations of $u_*$.
2. For every member of $\mathcal E$, solutions of (1) starting at that very profile converge as $\epsilon\downarrow0$ in $C([0,T],L^1_{\rm loc})$ for every finite $T$. Their limit solves the conservation law. The maps of the limit form a semigroup on $\mathcal E$, jointly continuous for time and spatial $L^1_{\rm loc}$. On $\mathcal D$ they agree with the small-BV flow.
3. If some characteristic has nonzero derivative along itself at a nearby state, the added family can be chosen to enter $\mathcal D$ in finite time and have finite total variation at every positive time. If all fields are linearly degenerate in a neighborhood, the added family instead translates.

This is an existence theorem on a constructed intermediate domain, as allowed in [Bressan, Open Problem 5](https://arxiv.org/abs/2310.16707). It asserts neither a whole fractional Sobolev ball nor well-posedness for arbitrary bounded data. In particular there is no assertion of uniqueness among all weak solutions. The family in part 3 can be chosen in any neighborhood where such a nonzero derivative occurs. Otherwise use the linearly degenerate construction. All smallness requirements may depend on the flux and the chosen neighborhood.

We give details of the two analytic estimates in [Pulse decay](pulse.md) and [Localization](locality.md). The separate [contact case](contact.md) covers linear degeneracy. [Sources and comparisons](sources.md) specify the inputs.

### The base domain

Use the small-variation identity-viscosity theorem of [Bianchini and Bressan](https://arxiv.org/abs/math/0111321), abbreviated BB. Work in a compact state neighborhood strictly inside the hyperbolicity region. We normalize about a constant state by an invertible linear change of variables whenever convenient. Identity diffusion is unchanged. Write $V_t^\epsilon$ for (1) and $S_t$ for its small-BV limit. On sufficiently small data the variation bound and the $L^1$ Lipschitz bound are uniform, with constants $C_{\rm v},L\ge1$. The bounds include time zero. We use the corresponding limiting finite speed of dependence. A smooth globally Lipschitz continuation of the flux can be used in constructing (1). The estimates below keep the solutions inside the original neighborhood on any fixed time interval for all sufficiently small $\epsilon$.

One may take for $\mathcal D$ the local $L^1$ closure of the forward saturation of a sufficiently small BV ball in a smaller state neighborhood. Start with states taking values in a closed small ball about $u_*$ and total variation at most $\delta$. Include every forward image, then take the closure. Choose $\delta$ and the radius small enough that these images, and also their closure by lower semicontinuity, lie inside the BB small-data range. Finite-speed dependence plus $L^1$ stability, applied to constant extensions from larger intervals, gives local $L^1$ continuity there. One can allow a fixed factor of extra variation for the end jumps by decreasing the initial thresholds. Time continuity follows from the uniform time modulus. Thus $\mathcal D$ is invariant and closed. Equivalently one can use the small-data domain in BB. The smallness margins below are chosen to enter the original ball. If working in $u_*+L^1$, one may restrict throughout to that invariant sector.

## 2. An assembly of pulses when one field steepens

First take a constant reference state $p$ where $D\lambda_i(p)r_i(p)\ne0$, and subtract it in the notation. Normalize coordinates as in [the pulse estimate](pulse.md). We write $e_1$ for the first coordinate vector after relabeling. Choose a nonnegative smooth one-hump function $H$ of height one supported in $[-1,1]$, nondecreasing to the maximum and nonincreasing afterwards. The initial data on group $j=1,2,\ldots$ are sums of disjoint pulses

$$
 g_{jk}(x)=h_{jk}e_1 H((x-x_{jk})/w_j),\qquad
 0\le h_{jk}\le a_j,\quad 1\le k\le n_j.
$$

The height cap, including for smaller or absent pulses, is the $a$ in the pulse estimate. We record its consequences here. Each isolated pulse and each of its limiting BB profiles at a later time has variation at most $C a_j$, amplitude at most $C a_j$ and $L^1$ mass at most $C a_j w_j$. Starting (1) from the pulse or from any one of those limiting profiles gives

$$
 {\rm TV}(V_t^\epsilon g)\le C_{\rm p}
       \left(a_j^{4/3}+\sqrt{a_j w_j/t}\right),\qquad t>0,     \tag{2}
$$

uniform in viscosity. The same bound holds in the limit. Constants can be enlarged once for the single restart from a limiting pulse. It is important that (2) is a bound for the diffusive solution itself.

### Parameters

Choose $0<\rho<1/(100(1+C_{\rm v}+L)^2)$, $b_j=b\rho^j$ with $b>0$ sufficiently small. Choose a small $m>0$ and large integers $n_j$ increasing at least geometrically. Set $a_j=m/n_j$. Take $n_j$ so large that

$$
 8(1+C_{\rm v})C_{\rm p}n_j a_j^{4/3} < b_j/16 .
$$

One can take a large first integer and a fixed integer ratio larger than $(2/\rho)^3$. Use equally spaced centers in $[2^{-j},2^{-j}+2^{-j-3}]$, one per equal subinterval at its midpoint. Use $d_j=2^{-j-6}/n_j$ as a conservative separation unit. Distances between centers, and from this group to all smaller groups (indices greater than $j$), exceed $4d_j$.

Choose $0<t_j<1$ decreasing, $t_{j+1}<t_j/16$, and $w_j=t_j a_j^2$. Choose $t_j$ sufficiently small relative to $d_j$ for the following requirements.

* Up to time $2t_j$, propagation cones with the speed from [Localization](locality.md) for the group and the entire higher-index tail remain disjoint, with gaps at least $2d_j$ between the individual pieces. Here the tail is treated as one piece.
* In comparing those $n_j+1$ pieces with the combined viscous solution up to $t_j$, for $0<\epsilon\le t_j$, the global $L^1$ and sup errors are at most $b_j/16$, and the $L^1$ gradient error at $t_j$ is at most $b_j/16$. These errors also tend to zero for fixed $j$ as $\epsilon\to0$.
* For the higher-viscosity case require $C_0\sum_{i\ge j}n_i a_i w_i/t_j\le b_j/8$, where $C_0$ includes the fixed pulse integral and the short heat estimate in [Localization](locality.md).

The second requirement follows by decreasing $t_j$ after $n_j$ is fixed. A bound is $C(n_j+1)(1+\epsilon^{-1})\exp((C t_j-c d_j)/\epsilon)$ for the indicated errors. The constants require only a common bound for the values and masses of the initial pieces. The third follows by choosing $n_j$ larger if needed, since $n_i a_i w_i=m t_i a_i^2$ and the times decrease geometrically. Thus no parameter choice is circular. For instance, after fixing $n_j$, take $t_j$ below a sufficiently small constant times $d_j^2 b_j^2/(n_j+1)^2$ as well as the preceding geometric restriction.

The support of the whole family lies in $[0,1]$. Amplitudes tend uniformly to zero toward the accumulation point. When all heights are maximal, the variation is $\sum_j 2m=\infty$. The product of the closed amplitude intervals is compact and its image is continuous in both sup and $L^1$ norm, by uniform tail bounds. This construction permits independent choices at arbitrarily small scales.

## 3. A uniform entry estimate for an infinite tail

Let $G_j=\sum_k g_{jk}$, $F_j=\sum_{i\ge j}G_i$ and $U_j^\epsilon(t)=V_t^\epsilon F_j$. All estimates are independent of the individual heights. We claim

$$
 {\rm TV}(U_j^\epsilon(t_j))\le b_j,\qquad
 \sup_{0\le t\le t_j}\|U_j^\epsilon(t)\|_1\le C b_j .           \tag{3}
$$

In particular no passage to small viscosity precedes the variation bound.

For fixed $\epsilon>0$ and every sufficiently high index, $t_j\le\epsilon$. In this case the short heat estimate at $t_j$ gives the first assertion directly, since $\sqrt{\epsilon t_j}\ge t_j$. The heat integral equation on $[0,t_j]$ bounds the sup norm by $Ca_j$ and the $L^1$ norm by $C\sum_{i\ge j}n_i a_i w_i$. This argument uses the actual infinite tail.

Now proceed downwards. For $\epsilon<t_j$ use the separated comparison with $n_j$ isolated pulses and one tail. At $t_j$ the pulses together cost at most $2 C_{\rm p} n_j a_j^{4/3}$ by (2) and $a_j\le1$. The tail already has variation at most $b_{j+1}$ at $t_{j+1}$ and subsequently costs at most $C_{\rm v} b_{j+1}$ by BB. Add the comparison error $b_j/16$. This proves the first assertion. At a restart time a perturbation with small variation and finite mass also has small sup norm, by its zero limit at infinity.

For the mass bound let $D_j$ be the supremum on the left of the second assertion. By the same separation on the whole interval, BB stability against zero on the tail after its entry, and the isolated mass bounds,

$$
 D_j\le C n_j a_j w_j+b_j/16+ L D_{j+1}.
$$

This yields the second assertion since $L\rho<1/2$. For the sup norm before entry, on each gap-midpoint cell the solution differs from its own isolated piece by at most $b_j/16$, by the one-sided estimate. Hence an upper bound on this norm is $b_j/16$ plus the maximum of $Ca_j$, the corresponding pre-entry bound on the next tail, and $C_{\rm v}b_{j+1}$. The short heat case starts this downward induction as well. All states stay arbitrarily near the reference state by our choices. This proves (3) without a small-variation assumption on the initial sum.

## 4. Convergence without subsequences

For fixed $j$ the restart values at $t_j$ in (3) are relatively compact in $L^1$ as $\epsilon\to0$, uniformly over the amplitude lists. Indeed use BV compactness on bounded intervals, then exponential localization outside an interval containing $[0,1]$ enlarged by the propagation cone. Their closure lies in the BB range by the strict smallness margins. On this compact set, BB convergence is uniform on bounded time intervals in $L^1$ by a finite net and the common Lipschitz bound. The same argument applies to each group of unaged pulses since it has finitely many parameters and each pulse is treated individually.

Denote by $\Delta_j$ the upper limit, as two viscosities independently go to zero, of the supremum of the $L^1$ difference of their $j$-tails over $[0,t_j]$ and all **common** amplitude lists. By (3), $\Delta_j\le 2C b_j$. For fixed $j$ both separated-comparison errors tend to zero and the finite group of isolated solutions has vanishing discrepancy. For the remaining tail up to $t_{j+1}$ the upper limit is at most $\Delta_{j+1}$. After that time compare each viscous evolution to the BB limit from its own restart value, and compare these two limiting evolutions by BB stability. This costs at most $L\Delta_{j+1}$ in the upper limit. Thus

$$
 \Delta_j\le L\Delta_{j+1}\le 2C L^k b_{j+k}\longrightarrow0 .
$$

From $t_j$ on use the same compact-set argument. We have proved convergence in $C([0,T],L^1)$ for every finite $T$, uniformly over the parameter product. Denote the limits by $U_j(t)$. They are jointly continuous in the amplitudes and time by the fixed-viscosity heat integral equation and uniform convergence. They solve the conservation law by passing to the distributional equation, since the states are bounded and the viscous term with both derivatives on the test vanishes.

We have also proved the two consistent representations

$$
 U_j(t)=
 \begin{cases}
 \sum_k S_t g_{jk}+ U_{j+1}(t),& 0\le t\le t_j,\\
 S_{t-t_j} U_j(t_j),& t\ge t_j .
 \end{cases}                                                   \tag{4}
$$

The pieces in the first line have disjoint support cones by localization. The notation uses background zero. At any positive time the expansion stops after a finite number of steps at a small-BV tail. In particular the variation at that time is finite.

## 5. Selection when starting on an orbit

It is essential here to restart from the limiting snapshot itself. Uniqueness of an unrestricted large-BV flow is not used.

Fix $s>0$. If $s\ge t_1$ the assertion is BB. Otherwise take $J$ with $t_{J+1}\le s<t_J$. At time $s$ the tail $U_{J+1}(s)$ has variation at most $C_{\rm v}b_{J+1}$, so selection from it and agreement with (4) follow from BB. Successively for $i=J,\ldots,1$, start a new viscous solution from the exact $U_i(s)$. Up to $t_i$ in the original clock, use the separated comparison for the finitely many pieces in (4) with their supports enlarged by the cones up to $s$. The gaps and the remaining time satisfy the same exponential separation with the chosen margins. Each isolated pulse converges to its continuation by the small-BV semigroup. The remaining tail does so by induction. Thus the new viscous solution converges to (4) up to $t_i$.

To go further we check variation of this **new** viscous solution at $t_i$ for all sufficiently small viscosities, with $s$ fixed. For a pulse, if $t_i-s\ge t_i/2$ use (2) from the limiting snapshot. Otherwise $s>t_i/2$, so use the inviscid (2) at $s$ and subsequently BB. Either way the group costs at most $3(1+C_{\rm v}) C_{\rm p} n_i a_i^{4/3}< b_i/16$. For $i=J$ the tail costs at most $C_{\rm v}^2 b_{i+1}$. For $i<J$ use the already proved variation bound $b_{i+1}$ at the new restart's entry time $t_{i+1}$ and then BB, at cost $C_{\rm v} b_{i+1}$. The derivative localization error tends to zero since $t_i-s>0$. This gives variation at most $b_i$. Stability and convergence from this entry time give the desired continuation on every bounded interval. The finite induction proves selection for every snapshot. Fixed-time value localization up to each entry and the small-BV bounds thereafter also keep the new viscous solutions in the flux neighborhood.

## 6. Reinstating the base state and forming the domain

If $p=u_*$ no change of background is needed. Otherwise choose the steepening point arbitrarily near $u_*$, which is possible unless there is an entire linearly degenerate neighborhood. In making this choice fix the BB margins near $u_*$ first. The linear coordinate changes have uniformly bounded condition numbers on a sufficiently small patch. After choosing $p$ one can decrease all pulse sizes again to accommodate the pulse constants. Use smooth outer transitions throughout to keep the initial family continuous.

Place the construction on a plateau of state $p$ with exterior $u_*$ and two smooth monotone transitions on the segment joining the states, so far from $[0,1]$ that their propagation cones up to $2t_1$ are separated from the pulse region by wide constant buffers. The plateau alone is in the small-BV range. Up to $t_1$ add its BB solution and the pulse perturbation over $p$ in the original coordinates. This is the actual viscosity limit. Indeed compare on the central cell with the pulse evolution on background $p$ and on the two exterior cells with the plateau evolution. For the interior comparison the infinite constant exterior difference can be treated using an exponentially decaying weight pointing out of each side, so its weighted integral up to the boundary of the gap costs at most $C\epsilon$ times the jump size before the gap factor. The exterior comparison uses the integrable central difference. These are precisely the one-sided estimates of [Localization](locality.md). For the two exterior waves the BB variation cost up to $t_1$ can be bounded by $C{\rm TV}(\text{plateau})$ also after one restart. The derivative comparison at $t_1$ again has vanishing error. The same argument on $[s,t_1]$ works from each limiting snapshot $s<t_1$, with its central pulse part treated by Section 5. The plateau contribution and $b_1$ together are chosen strictly within the original small ball in Section 1. Thereafter use BB. The gap to the exterior can be fixed uniformly for the amplitude family. Denote the resulting orbits by $X(\alpha,t)$.

Adjoin to $\mathcal D$ the set of $X(\alpha,s)$ for all amplitude lists $\alpha$ and $0\le s\le t_1$. It is compact by joint continuity. Its evolution at time $t$ is $X(\alpha,s+t)$. This prescription is single-valued even for different representations or on overlap with $\mathcal D$, by the uniqueness of the viscosity limit from the given snapshot. It is invariant and has the semigroup property. Joint continuity on the compact added set follows by extracting converging parameter and time subsequences from any converging sequence of snapshots. The two closed pieces agree on their intersection, so give joint continuity on their union. This proves the first branch. The other branch is proved in [the contact construction](contact.md).

## 7. How widespread the singular variation can be

**Strengthening.** For any nonempty compact perfect nowhere dense set $K\subset(0,1)$ the added family can be chosen to include a continuous profile for which the set of points with infinite variation in every neighborhood is **exactly** $K$. In particular this set can have positive Lebesgue measure. The assertion concerns variation, not failure of pointwise continuity.

In the steepening construction, enumerate the bounded complementary intervals in the convex hull of $K$. Place the $j$-th group in the middle half of the $j$-th interval of length $\ell_j$ and take $d_j=\ell_j/(32 n_j)$, reducing $t_j$ as necessary. All other groups lie outside that interval. There is one modification of the localization argument because the remaining tail need no longer lie on a single side.

For clarity take the two halves of the remaining tail as **one joint initial datum** supported outside the middle region. Compare with its joint evolution on the two exterior cells. On each central pulse cell compare with its single pulse as before. The boundary between the central cells and each exterior cell is placed in the free margin at distance at least $d_j$ from each nearest support, also after the allowed cone enlargement. Inside the whole central region the joint tail is exponentially small by the two-sided comparison with the zero state. Each single pulse is exponentially small outside its own cell. Applying Section 2 of [Localization](locality.md) in these cells gives the same $C(n_j+1)$ factor, for the derivative too. At a limiting restart the tail still vanishes in the corresponding central cone by the same localization. Thus the variation induction, convergence and restart proof require no splitting of the tail into separately restarted flows. The tail sup and mass bounds, compactness and continuity are unchanged.

Take every amplitude maximal. Each neighborhood of a point of $K$ contains infinitely many whole complementary intervals. Indeed take two distinct points of $K$ in that neighborhood with infinitely many points of $K$ between them, using perfection. A finite list of intervening gaps would leave either an interval in $K$ or at most finitely many points. Every whole gap contributes $2m$ to the initial variation in normalized coordinates. Away from $K$ there are locally only finitely many smooth pulses. The far plateau construction, if used, only adds finite variation. The two smooth transitions of Section 6 also preserve continuity of the initial profile.

In the contact construction one may put in each such gap a **finite** block of teeth of total variation bounded below by a fixed positive constant. For gap $j$ choose a large integer $n$ with $1/n<\ell_j/2$ and $\lfloor e^{n^2}/n\rfloor$ teeth of width $e^{-n^2}$, slope magnitude $n$. The scalar variation per gap before a common scaling is at least $1/2$ for sufficiently large $n$. The same global modulus proof from [the contact construction](contact.md) applies and the curve is bi-Lipschitz.

For example one can construct $K$ by starting with a closed interval in $(0,1)$ and removing at stage $j\ge1$ the middle relative fraction $2^{-j-1}$ of every remaining interval. The maximum length tends to zero and the remaining measure is at least half the initial length by the finite product inequality. Finally, the local domain need not single out an origin. In the pulse case one may adjoin all spatial translates of the compact added set. Uniform boundedness of the support cones up to $t_1$ implies that shifts escaping to infinity have local limit $u_*$, also over any bounded future time interval by BB propagation after entry. The same compactness and gluing argument applies.
